"""
ICGC.py
============================
Fetch the ICGC (Institut Cartogràfic i Geològic de Catalunya) earthquake
catalog and convert it to the .obs bulletin format.

Step 1 — get_all_codes  : fetch all event codes for the date range.
Step 2 — fetch_catalog  : download the GSE2 bulletin for each code.
Step 3 — write_catalog_to_obs : parse the GSE2 file and write .obs.

The download takes 3 to 4 hours for 2020-2025, but it can be interrupted: every
bulletin is saved as it arrives, and running it again requests only the missing
ones. Delete <file-name> to download everything again.

Usage
-----
    python fetch_obs/ICGC.py \\
        --file-name   org_catalogs/ICGC_20-25.txt \\
        --code-name   org_catalogs/CODES_ICGC_20-25.txt \\
        --error-name  org_catalogs/ERR_ICGC_20-25.txt \\
        --save-name   obs/ICGC_20-25.obs \\
        --start-year  2020 --start-month 1 \\
        --end-year    2025 --end-month   12
"""

import argparse
import logging
import os
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime as dt, timedelta

import requests
from obspy import UTCDateTime


logger = logging.getLogger('fetch_obs.ICGC')

_DEFAULT_LOG_DIR = 'fetch_obs/console_output/'

_URL        = 'https://sismocat.icgc.cat/siswebclient/index.php'
_ERROR_PAGE = "S'ha produit un error"   # sent with HTTP status 200

# ICGC takes about 1.6 s to build a bulletin, whatever its size, and serves about one per
# second in total (measured on 2026-12-28): beyond 3 requests at once, each one only waits longer.
_N_WORKERS    = 3
_TIMEOUT      = 30     # s
_N_TRIES      = 3      # per request
_RETRY_WAIT   = 2      # s, times the number of failed tries
_PASS_WAIT    = 60     # s, before the failed bulletins are all requested once more
_MAX_FAILURES = 20     # failed bulletins in a row before the download stops

# ICGC lists a few events for which it only returns its error page (16 of 10 481 in 2020-2025).
# Above this fraction of the codes, the download is considered incomplete.
_MAX_NO_BULLETIN = 0.01


def _setup_logger(log_dir):
    os.makedirs(log_dir, exist_ok=True)
    basename  = os.path.splitext(os.path.basename(__file__))[0]
    timestamp = dt.now().strftime('%Y%m%d_%H%M%S')
    log_path  = os.path.join(log_dir, f"{basename}_{timestamp}.log")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    handler = logging.FileHandler(log_path, encoding='utf-8')
    handler.setFormatter(logging.Formatter('%(levelname)s %(message)s'))
    logger.addHandler(handler)
    return log_path


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class ICGCParams:
    """
    Configuration for fetching and converting the ICGC catalog.

    Attributes
    ----------
    file_name   : str — path for the downloaded GSE2 catalog
    code_name   : str — path for the event codes file
    error_name  : str — path for the error log
    save_name   : str — path for the .obs output file
    start_year  : int — query start year
    start_month : int — query start month
    end_year    : int — query end year
    end_month   : int — query end month
    mag_min     : float — minimum magnitude (default: -5, i.e. all events)
    """
    file_name:   str
    code_name:   str
    error_name:  str
    save_name:   str
    start_year:  int
    start_month: int
    end_year:    int
    end_month:   int
    mag_min:     float = -5


class IncompleteDownloadError(RuntimeError):
    """Part of the ICGC catalog could not be downloaded."""


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _iter_months(start_year, start_month, end_year, end_month):
    """Yield (year, month_str) tuples for every month in the date range."""
    year, month = start_year, start_month
    while (year < end_year) or (year == end_year and month <= end_month):
        yield year, f'{month:02d}'
        month += 1
        if month > 12:
            month = 1
            year += 1


_thread_data = threading.local()


def _get(params, is_valid):
    """
    Request a page of the ICGC website, up to _N_TRIES times.

    Parameters
    ----------
    params   : dict — URL parameters
    is_valid : callable(bytes) -> bool — whether the content is the expected one

    Returns
    -------
    (content, None) on success or (None, reason) on failure, reason being _ERROR_PAGE
    when ICGC answered with its error page.
    """
    if not hasattr(_thread_data, 'session'):   # one connection per thread, kept open
        _thread_data.session = requests.Session()

    reason = None
    for n_failed in range(_N_TRIES):
        time.sleep(_RETRY_WAIT * n_failed)
        try:
            response = _thread_data.session.get(_URL, params=params, timeout=_TIMEOUT)
        except requests.exceptions.RequestException as e:
            reason = type(e).__name__
            continue
        if response.status_code != 200:
            reason = f'HTTP status {response.status_code}'
        elif _ERROR_PAGE.encode() in response.content:
            reason = _ERROR_PAGE
        elif not is_valid(response.content):
            reason = 'unexpected or truncated content'
        else:
            return response.content, None
    return None, reason


def _get_codes(year, month):
    """
    Fetch the list of event codes from the ICGC website for a given month.

    Returns
    -------
    (list[str], None) on success or (None, reason) on failure.
    """
    params = {'seccio': 'llistat', 'area': 'locals', 'any': year, 'mes': int(month), 'idioma': 'ca'}
    content, reason = _get(params, lambda c: b'</html>' in c)
    if content is None:
        return None, reason

    lines  = content.decode('utf-8', errors='ignore').split('<a class')[1:]
    codes  = [event.split('>')[1].rstrip('</a') for event in lines]
    return codes, None


def _bulletin_code(bulletin):
    """Event code of a complete GSE2 bulletin (bytes), or None if anything is missing."""
    lines = bulletin.splitlines()
    if (not bulletin.startswith(b'DATA_TYPE') or not bulletin.endswith(b'\r\n\r\n')
            or not any(line.startswith(b'Sta ') for line in lines)):
        return None
    fields = lines[1].split()
    return fields[1].decode() if len(fields) > 1 and fields[0] == b'Event' else None


def _get_bulletin(code):
    """Fetch the GSE2 bulletin of an event: (content, None) or (None, reason)."""
    return _get({'seccio': 'gse', 'codi': code}, lambda c: _bulletin_code(c) == code)


def _read_bulletins(file_name):
    """Read a GSE2 file as {code: bulletin (bytes)}; bulletins cut short are left out."""
    if not os.path.exists(file_name):
        return {}
    with open(file_name, 'rb') as f:
        blocks = [b'DATA_TYPE' + block for block in f.read().split(b'DATA_TYPE')[1:]]
    return {_bulletin_code(b): b for b in blocks if _bulletin_code(b) is not None}


def _read_codes(code_name):
    """Read the event codes written by get_all_codes."""
    with open(code_name, 'r', encoding='utf-8', errors='ignore') as f:
        return [line.split(',')[0].strip() for line in f if line.strip()]


def _safe_float(s):
    """Convert a string to float, returning None on failure."""
    try:
        return float(s.strip())
    except Exception:
        return None


def _open_catalog(file_name):
    """Read a catalog file and return its lines."""
    with open(file_name, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()
    logger.info(f"Catalog loaded: {file_name} ({len(lines)} lines)")
    return lines


def _next_day(year, month, day):
    """'YYYYMMDD' of the day after year-month-day (month and year roll over)."""
    return (dt(int(year), int(month), int(day)) + timedelta(days=1)).strftime('%Y%m%d')


def _download_bulletins(codes, part_name, max_no_bulletin):
    """
    Download the bulletins of a list of codes, appending each one to part_name as it arrives.

    Stops early after _MAX_FAILURES failures in a row, or more than max_no_bulletin error pages.

    Returns
    -------
    (bulletins, no_bulletin, failed, stopped) :
        ({code: bytes}, list of codes, {code: reason}, bool)
    """
    bulletins, no_bulletin, failed = {}, [], {}
    n_in_a_row = 0
    stopped    = False
    t0         = time.time()
    executor   = ThreadPoolExecutor(_N_WORKERS)
    try:
        with open(part_name, 'ab') as f:
            futures = {executor.submit(_get_bulletin, code): code for code in codes}
            for n, future in enumerate(as_completed(futures), start=1):
                code = futures[future]
                content, reason = future.result()
                if content is not None:
                    f.write(content)
                    f.flush()
                    bulletins[code] = content
                    n_in_a_row = 0
                elif reason == _ERROR_PAGE:
                    no_bulletin.append(code)
                else:
                    failed[code] = reason
                    n_in_a_row += 1

                if n % 100 == 0 or n == len(codes):
                    rate = (time.time() - t0) / n
                    print(f'  {n}/{len(codes)}  {rate:.2f} s per event, '
                          f'{(len(codes) - n) * rate / 60:.0f} min left', flush=True)
                if n_in_a_row >= _MAX_FAILURES or len(no_bulletin) > max_no_bulletin:
                    print('  ICGC does not answer properly any more: download stopped')
                    stopped = True
                    break
    finally:
        executor.shutdown(wait=False, cancel_futures=True)
    return bulletins, no_bulletin, failed, stopped


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def get_all_codes(parameters):
    """
    Fetch all event codes for the full date range and write them to code_name.

    A month that cannot be fetched stops the function, and code_name is left as it was.

    Parameters
    ----------
    parameters : ICGCParams

    Returns
    -------
    dict with keys: output (code_name), errors (error_name)
    """
    codes = []
    with open(parameters.error_name, 'w') as fe:
        fe.write('### ERRORS DURING CODES FETCH\n')
        for year, month in _iter_months(
            parameters.start_year, parameters.start_month,
            parameters.end_year,   parameters.end_month,
        ):
            month_codes, reason = _get_codes(year, month)
            if month_codes is None:
                fe.write(f'{year}-{month} : error {reason}\n')
                raise IncompleteDownloadError(f'ICGC event list of {year}-{month}: {reason}')
            codes += [f'{code}, {year}-{month}\n' for code in month_codes]

    with open(parameters.code_name, 'w') as f:
        f.writelines(codes)

    print(f'Codes file written  → {parameters.code_name}')
    print(f'Errors file written → {parameters.error_name}')
    return {'output': parameters.code_name, 'errors': parameters.error_name}


def fetch_catalog(parameters):
    """
    Download the GSE2 bulletin of each event code and write them to file_name.

    Bulletins already in file_name, or in file_name + '.part' after an interruption,
    are not requested again. New ones are appended to the '.part' file as they arrive;
    file_name is written, in the order of code_name, only once the download is complete.

    Parameters
    ----------
    parameters : ICGCParams

    Returns
    -------
    dict with keys: output, n_events, n_downloaded, n_no_bulletin

    Raises
    ------
    IncompleteDownloadError
        If bulletins are missing at the end. Running again requests only those.
    """
    part_name = parameters.file_name + '.part'
    codes     = _read_codes(parameters.code_name)
    bulletins = {**_read_bulletins(parameters.file_name), **_read_bulletins(part_name)}
    missing   = [code for code in codes if code not in bulletins]
    print(f'ICGC: {len(codes)} events, {len(codes) - len(missing)} already downloaded')

    max_no_bulletin = _MAX_NO_BULLETIN * len(codes)
    new, no_bulletin, failed, stopped = _download_bulletins(missing, part_name, max_no_bulletin)
    bulletins.update(new)
    if failed and not stopped:
        print(f'  {len(failed)} failed, requested once more in {_PASS_WAIT} s')
        time.sleep(_PASS_WAIT)
        new, more_no_bulletin, failed, stopped = _download_bulletins(
            list(failed), part_name, max_no_bulletin)
        bulletins.update(new)
        no_bulletin += more_no_bulletin

    with open(parameters.error_name, 'a') as fe:
        fe.write('### ERRORS DURING EVENTS FETCH\n')
        for code in no_bulletin:
            fe.write(f'{code} : no bulletin (ICGC error page)\n')
        for code, reason in failed.items():
            fe.write(f'{code} : {reason}\n')

    n_missing = sum(code not in bulletins for code in codes)
    if n_missing > len(no_bulletin) or len(no_bulletin) > max_no_bulletin:
        raise IncompleteDownloadError(
            f'{n_missing} of {len(codes)} ICGC bulletins are missing (see {parameters.error_name}). '
            f'The others are saved: run again to request only the missing ones.'
        )

    with open(parameters.file_name + '.tmp', 'wb') as f:
        f.writelines(bulletins[code] for code in codes if code in bulletins)
    os.replace(parameters.file_name + '.tmp', parameters.file_name)
    os.remove(part_name)

    print(f'Catalog written → {parameters.file_name}')
    print(f'Listed by ICGC but without a bulletin: {len(no_bulletin)} (see {parameters.error_name})')
    return {
        'output':        parameters.file_name,
        'n_events':      len(codes) - n_missing,
        'n_downloaded':  len(missing) - len(no_bulletin),
        'n_no_bulletin': len(no_bulletin),
    }


def write_catalog_to_obs(parameters, log_dir=None):
    """
    Convert the ICGC GSE2 catalog to the .obs bulletin format.

    Only manual P/S picks are written ('m' in the first Qual column; the next two hold
    the polarity and the onset), and those ICGC did not use to locate the event ('___'
    in the Def column) are dropped. Only that explicit value drops a pick, and any value
    other than '___' and 'T__' is counted in the log: no unused manual pick was found in
    the 294 events checked.

    Parameters
    ----------
    parameters : ICGCParams
    log_dir    : str, optional — log directory; default: fetch_obs/console_output/

    Returns
    -------
    dict with key: output

    Raises
    ------
    IncompleteDownloadError
        If file_name lacks more than _MAX_NO_BULLETIN of the events of code_name.
    """
    log_path = _setup_logger(log_dir or _DEFAULT_LOG_DIR)
    logger.info(f"Log file   : {log_path}")
    logger.info(f"Input file : {parameters.file_name}")
    logger.info(f"Output file: {parameters.save_name}")
    logger.info(f"mag_min    : {parameters.mag_min}")

    codes     = _read_codes(parameters.code_name)
    bulletins = _read_bulletins(parameters.file_name)
    n_missing = sum(code not in bulletins for code in codes)
    logger.info(f"Events listed by ICGC without a bulletin: {n_missing} of {len(codes)}")
    if n_missing > _MAX_NO_BULLETIN * len(codes):
        raise IncompleteDownloadError(
            f'{parameters.file_name} holds only {len(codes) - n_missing} of the {len(codes)} events '
            f'of {parameters.code_name}: complete the download first.'
        )

    lines = _open_catalog(parameters.file_name)

    n_events            = 0
    n_skipped_mag       = 0
    n_picks             = 0
    n_picks_skip_phase  = 0
    n_picks_skip_manual = 0
    n_picks_skip_unused = 0
    n_picks_def_unknown = 0

    with open(parameters.save_name, 'w') as f:
        f.write(f'### Catalog generated on the {UTCDateTime()}\n')
        f.write('### Year Month Day Hour Min Sec Lat Lon Dep Mag MagType MagAuthor PhaseCount HorUncer VerUncer AzGap RMS\n')
        f.write('### Code Ins Comp Onset Phase Dir Date HHMM S.MS Err ErrMag CodaDur P2PAmp PeriodAmp # RealPhase Channel PickOrigin PGV\n')
        f.write('\n')

        for ind, line in enumerate(lines):
            if not line.startswith('DATA_TYPE'):
                continue

            # Event header: 3rd line after DATA_TYPE
            event_info = lines[ind + 3].rstrip('\n')
            year       = event_info[0:4].strip()
            month      = event_info[5:7].strip()
            day        = event_info[8:10].strip()
            ev_hour    = event_info[11:13].strip()
            minute     = event_info[14:16].strip()
            second     = event_info[17:22].strip()
            latitude   = _safe_float(event_info[36:44])
            longitude  = _safe_float(event_info[45:54])
            depth      = _safe_float(event_info[71:76])
            az_gap     = _safe_float(event_info[92:97])
            rms        = _safe_float(event_info[30:35])

            # Magnitude: 6th line after DATA_TYPE
            mag_info       = lines[ind + 6].rstrip('\n')
            magnitude      = _safe_float(mag_info[6:10])   # sign included
            magnitude_type = mag_info[0:6].strip()
            mag_author     = mag_info[20:29].strip()

            phases_count = _safe_float(event_info[89:93])

            if magnitude is None or magnitude < parameters.mag_min:
                n_skipped_mag += 1
                continue

            f.write(
                f"# {year} {month.lstrip('0')} {day.lstrip('0')} "
                f"{ev_hour.lstrip('0') if ev_hour != '00' else '0'} "
                f"{minute.lstrip('0') if minute != '00' else '0'} "
                f"{second[1:] if second.startswith('00') else second.lstrip('0')} "
                f"{latitude} {longitude} {depth} {magnitude} "
                f"{magnitude_type} {mag_author} {phases_count} None None {az_gap} {rms}\n"
            )
            n_events += 1

            # Phases: from 11th line after DATA_TYPE
            phase_ind = ind + 11
            while phase_ind < len(lines) and lines[phase_ind].strip():
                phase_info = lines[phase_ind].rstrip('\n')

                phase_name = phase_info[19:27].strip()
                if (not phase_name.lower().startswith('p') and
                        not phase_name.lower().startswith('s')):
                    n_picks_skip_phase += 1
                    phase_ind += 1
                    continue
                if phase_info[99:100] != 'm':
                    n_picks_skip_manual += 1
                    phase_ind += 1
                    continue
                time_defining = phase_info[73:76]   # Def column: 'T__' = time used in the location
                if time_defining == '___':
                    n_picks_skip_unused += 1
                    phase_ind += 1
                    continue
                if time_defining != 'T__':
                    n_picks_def_unknown += 1

                network   = phase_info[114:116].strip()
                station   = phase_info[0:7].strip()
                phase     = phase_name
                hr        = phase_info[28:30].strip()
                mn        = phase_info[31:33].strip()
                sc        = phase_info[34:36].strip()
                ms        = phase_info[37:41].strip()
                error_mag = '0.05' if phase.lower().startswith('p') else '0.15'

                code       = (network + '.' + station).ljust(9)
                phase_type = phase[0].ljust(6)
                if ev_hour == '23' and hr == '00':   # pick after midnight: next calendar day
                    date = _next_day(year, month, day)
                else:
                    date = year + month + day
                hours   = hr + mn
                seconds = sc + '.' + ms

                f.write(
                    f"{code} {'?'.ljust(4)} {'?'.ljust(4)} {'?'.ljust(1)} {phase_type} {'?'.ljust(1)} "
                    f"{date} {hours} {seconds} {'GAU'.ljust(3)} {error_mag.ljust(9)} "
                    f"{'-1.00e+00'.ljust(9)} {'-1.00e+00'.ljust(9)} {'-1.00e+00'.ljust(9)}"
                    f" # {phase.ljust(6)} {'None'.ljust(4)} {'ICGC'.ljust(9)} {'None'.ljust(4)}\n"
                )
                n_picks += 1
                phase_ind += 1

            f.write('\n')

    logger.info(f"Events written                   : {n_events}")
    logger.info(f"Events skipped (magnitude filter): {n_skipped_mag}")
    logger.info(f"Picks written                    : {n_picks}")
    logger.info(f"Picks skipped (wrong phase)      : {n_picks_skip_phase}")
    logger.info(f"Picks skipped (non-manual)       : {n_picks_skip_manual}")
    logger.info(f"Picks skipped (unused by ICGC)   : {n_picks_skip_unused}")
    if n_picks_def_unknown:
        logger.warning(f"Picks kept with an unexpected Def value: {n_picks_def_unknown}")
    logger.info(f"Output: {parameters.save_name}")
    return {'output': parameters.save_name}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description='Fetch the ICGC catalog (codes → GSE2 → .obs).'
    )
    parser.add_argument('--file-name',   required=True)
    parser.add_argument('--code-name',   required=True)
    parser.add_argument('--error-name',  required=True)
    parser.add_argument('--save-name',   required=True)
    parser.add_argument('--start-year',  type=int, required=True)
    parser.add_argument('--start-month', type=int, required=True)
    parser.add_argument('--end-year',    type=int, required=True)
    parser.add_argument('--end-month',   type=int, required=True)
    parser.add_argument('--mag-min',     type=float, default=-5)
    args = parser.parse_args()

    params = ICGCParams(
        file_name   = args.file_name,
        code_name   = args.code_name,
        error_name  = args.error_name,
        save_name   = args.save_name,
        start_year  = args.start_year,
        start_month = args.start_month,
        end_year    = args.end_year,
        end_month   = args.end_month,
        mag_min     = args.mag_min,
    )
    get_all_codes(params)
    fetch_catalog(params)
    write_catalog_to_obs(params)


if __name__ == '__main__':
    main()
