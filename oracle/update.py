"""oracle update: is there a newer Oracle on PyPI, and its installation in the environment of this one.

Nothing is ever installed by itself. oracle serve asks PyPI for the last version, once a day at most, and the pages say
it (ORACLE_NO_UPDATE_CHECK=1: never asked). Refused while a run goes on this computer: its programs would change under
it. Nothing about the user is sent.
"""
import importlib.metadata
import json
import os
import re
import shutil
import subprocess
import sys
import time

from . import __version__

PACKAGE = "oracle-orbits"
URL = os.environ.get("ORACLE_PYPI") or f"https://pypi.org/pypi/{PACKAGE}/json"   # the variable: for tests
HOME = os.path.expanduser(os.environ.get("ORACLE_HOME") or os.path.join("~", ".oracle"))
KNOWN = os.path.join(HOME, "update.json")            # the last version seen, and when
STATE = os.path.join(HOME, "update-state.json")      # the installation under way, or how the last one ended
LOG = os.path.join(HOME, "update.log")
DAY, HOUR = 86400, 3600


def key(v):
    """0.1.0b2 -> (0, 1, 0, 0, 2), 0.1.0 -> (0, 1, 0, 1, 0): a beta comes before its final version. None: not ours."""
    m = re.fullmatch(r"(\d+)\.(\d+)\.(\d+)(?:b(\d+))?", v)
    return m and (int(m[1]), int(m[2]), int(m[3]), 0 if m[4] else 1, int(m[4] or 0))


def newest(releases, current):
    """The newest version of PyPI, withdrawn ones left out. The betas are only for those who have one."""
    beta = "b" in current
    ok = [v for v, files in releases.items()
          if key(v) and (beta or "b" not in v) and any(not f.get("yanked") for f in files)]
    return max(ok, key=key, default=None)


def editable():
    """Installed from a clone (pip install -e), or run from one: updated with git, not from here."""
    # the sources beside this package. Not the metadata alone: from the folder of the clone, Python reads its egg-info
    if os.path.exists(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "pyproject.toml")):
        return True
    try:
        text = importlib.metadata.distribution(PACKAGE).read_text("direct_url.json") or "{}"
        return bool(json.loads(text).get("dir_info", {}).get("editable"))
    except (importlib.metadata.PackageNotFoundError, ValueError):
        return True


def read(path):
    try:
        with open(path) as f:
            d = json.load(f)
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def write(path, d):
    try:
        os.makedirs(HOME, exist_ok=True)
        tmp = f"{path}.{os.getpid()}.tmp"
        with open(tmp, "w") as f:
            json.dump(d, f)
        os.replace(tmp, path)
    except OSError:
        pass


def check(force=False):
    """{current, latest, available, clone}: from PyPI, or from what it said less than a day ago. Offline: nothing new.
    From a clone, a newer version is only said: git installs it."""
    out = dict(current=__version__, latest=None, available=False, clone=editable())
    if not force and os.environ.get("ORACLE_NO_UPDATE_CHECK"):
        return out
    known = read(KNOWN)
    age = time.time() - (known.get("t") or 0)
    latest = known.get("latest")
    if force or known.get("current") != __version__ or not 0 <= age < (DAY if known.get("ok") else HOUR):
        import urllib.request
        ok = False
        try:
            req = urllib.request.Request(URL, headers={"User-Agent": "oracle-orbits"})
            with urllib.request.urlopen(req, timeout=5) as r:
                latest, ok = newest(json.loads(r.read().decode())["releases"], __version__), True
        except (OSError, ValueError, KeyError, AttributeError, TypeError):
            if force:
                raise ValueError("PyPI does not answer.")
        write(KNOWN, dict(t=time.time(), ok=ok, latest=latest, current=__version__))
    out["latest"] = latest
    out["available"] = bool(latest and key(latest) and key(__version__) and key(latest) > key(__version__))
    return out


def runs_under_way():
    """Whether an oracle run goes on this computer (of any user: the environment may be shared)."""
    try:
        text = subprocess.run(["ps", "-A", "-o", "command="], capture_output=True, text=True, timeout=10).stdout
    except (OSError, subprocess.SubprocessError):
        return False
    # the program itself, not a command that only names it (an editor, a grep): the Fortran, or oracle run, as a
    # script (python .../bin/oracle run) or a module (python -m oracle run)
    return any(re.match(r"(\S*/)?astrom_(univ_)?mcmco(_par)?(\s|$)"
                        r"|(\S*/)?[Pp]ython[\d.]*\s+(-m\s+|\S*/)oracle\s+(run|continue)\s", x) for x in text.splitlines())


def command(version):
    """The command that installs this version in this environment, or None."""
    spec = f"{PACKAGE}=={version}"                       # the version said to the user, betas included
    extra = os.environ.get("ORACLE_PIP_ARGS", "").split()                          # for tests
    pip = subprocess.run([sys.executable, "-m", "pip", "--version"], capture_output=True, text=True)
    if not pip.returncode:
        n = re.match(r"pip (\d+)\.(\d+)", pip.stdout)     # since 24.1, it can say how far the download is
        raw = ["--progress-bar", "raw"] if n and (int(n[1]), int(n[2])) >= (24, 1) else []
        return [sys.executable, "-m", "pip", "install", "--disable-pip-version-check", *raw, *extra, spec]
    if shutil.which("uv"):                               # an environment made by uv has no pip
        return ["uv", "pip", "install", "--python", sys.executable, *extra, spec]
    return None


def install(cmd):
    """Runs the command, its output shown as it comes. None, or why it failed: its own last error, for the page."""
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
    lines, said = [], 0
    for line in p.stdout:
        n = re.match(r"Progress (\d+) of (\d+)\s*$", line)
        if n:                                                # the download, for the bar of the page
            done = int(n[1]) / max(1, int(n[2]))
            if time.time() - said > .2 or done >= 1:
                said = time.time()
                write(STATE, dict(state="running", pid=os.getpid(), download=round(done, 3) if done < 1 else None))
            continue
        print(line, end="", flush=True)
        if line.strip():
            lines.append(line.strip())
    if not p.wait():
        return None
    # pip: the lines "ERROR: ..." (the last says the most); uv and the compilation of Oracle: "error: ...", "oracle: ..."
    if any(re.search(r"connection (broken|error)|failed to establish|name resolution|network is unreachable", x, re.I) for x in lines):
        own = ["PyPI cannot be reached."]                 # pip only says that it found no version
    else:
        own = [x for x in lines if x.startswith("oracle: ")]
    errors = own or [x for x in lines if x.lower().startswith("error")] or lines
    why = re.sub(r"^(error|oracle):\s*", "", errors[-1], flags=re.I) if errors else "no message"
    more = "" if sys.stdout.isatty() else f" Details in {LOG.replace(os.path.expanduser('~'), '~')}."   # in a terminal, they are above
    return why[:300].rstrip(".") + "." + more


def alive(pid):
    try:
        os.kill(int(pid), 0)
        return True
    except (OSError, ValueError, TypeError):
        return False


def state():
    """The installation started last: running, done, failed (with a message), or {}."""
    s = read(STATE)
    if s.get("state") == "running" and not alive(s.get("pid")):
        s = dict(state="failed", message=f"The update stopped. See {LOG}.")
    return s


def start():
    """From the page: the update in the background, in its own session (oracle serve starts again meanwhile)."""
    if state().get("state") == "running":
        return dict(started=True)
    c = check()
    if c["clone"]:
        raise ValueError("This Oracle comes from a clone. Update it with git pull, then make compile.")
    if not c["available"]:
        raise ValueError("Oracle is up to date.")
    if runs_under_way():
        raise ValueError("A run is under way on this computer. Update once it is over, or stopped.")
    os.makedirs(HOME, exist_ok=True)
    with open(LOG, "a") as log:
        p = subprocess.Popen([sys.executable, "-m", "oracle", "update"], stdin=subprocess.DEVNULL, stdout=log,
                             stderr=subprocess.STDOUT, start_new_session=True)
    write(STATE, dict(state="running", pid=p.pid))
    import threading
    threading.Thread(target=p.wait, daemon=True).start()     # no zombie left, which would count as alive
    return dict(started=True)


def update():
    """oracle update."""
    if editable():
        print("oracle: this Oracle comes from a clone. Update it with git pull, then make compile.")
        return 1
    try:
        c = check(force=True)
    except ValueError as e:
        write(STATE, dict(state="failed", message=str(e)))
        print(f"oracle: {e}")
        return 1
    if not c["available"]:
        write(STATE, dict(state="done"))
        print(f"oracle: {__version__} is the last version.")
        return 0
    cmd = command(c["latest"])
    if runs_under_way():
        message = "A run is under way on this computer. Update once it is over, or stopped."
    elif not cmd:
        message = f"No pip in this environment. Install {PACKAGE}=={c['latest']} as you installed Oracle."
    else:
        message = None
        print(f"oracle: {__version__} -> {c['latest']}", flush=True)
        write(STATE, dict(state="running", pid=os.getpid()))
        message = install(cmd)
    if message:
        write(STATE, dict(state="failed", message=message))
        print(f"oracle: {message}")
        return 1
    write(STATE, dict(state="done"))
    print(f"oracle: {c['latest']} is installed. If oracle serve runs, it starts again by itself.")
    return 0
