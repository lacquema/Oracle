"""oracle serve: the site on this computer, with the folders of runs it can read, for the Follow page.

    oracle serve start [--port N] [--foreground]   start it now, in the background (a port given is kept); oracle open
                                             opens the pages, and starts it if needed
    oracle serve status                      the ones running on this computer, with their ports
    oracle serve stop                        stop it (the runs under way go on)
    oracle serve start --login                     start it now and at each login, by the system (macOS, Linux, Windows
                                             through WSL)
    oracle serve stop --login                stop it, and no longer at login

It serves the pages of the site and a small API on http://localhost:<port>, on this computer only (127.0.0.1). The page
and the data come from the same address, so every browser can follow the runs live, and the folders are kept by their
path (in ~/.oracle/folders.json, or ORACLE_HOME), not by the browser. On a server, an SSH tunnel brings it to the laptop:

    ssh -L 8765:localhost:8765 server      then open http://localhost:8765/follow.html

API (JSON):
    GET  /api/hello                       the version of Oracle, the computer, whether it has a desktop (to open a folder)
    GET  /api/update                      the last version of Oracle on PyPI, whether it is newer, the update under way
    POST /api/update                      install it (oracle update), in the background
    GET  /api/login                       whether the system starts oracle serve at each login, or could
    POST /api/login                       start it at each login (oracle serve start --login)
    GET  /api/folders                     the folders kept: id, path, name, open, ok (it exists)
    POST /api/folders        {path}       add a folder (~ allowed) that holds runs
    POST /api/folders/<id>   {open, closed}  remember whether its zone is open, and which systems are folded
    DELETE /api/folders/<id>              forget it (nothing is deleted on the disk)
    GET  /api/list?folder=<id>            its files, 3 levels down: path, size, mtime
    GET  /api/file?folder=<id>&path=...   one of them
    GET  /api/browse?path=...&files=1     what a folder holds (the home by default), for the chooser of the pages:
                                          its folders (runs counted, a run with its state), with files=1 its files
    GET  /api/read?path=...               a file chosen in that chooser (under the home only; needs X-Oracle)
    GET  /api/find?name=...               the folders of that name (a folder dropped on the page: the browser gives
                                          its name, not its path)
    POST /api/continue       {folder, run}  continue a stopped run (oracle continue), in the background
    POST /api/stop           {folder, run}  stop a run under way on this computer (as Ctrl-C), ready to continue
    POST /api/open           {folder, run}  show the folder of a run in the file manager of this computer
    POST /api/trash          {folder, run}  move the folder of a run to the Trash of this computer (stopped first if under way)
    POST /api/note     {folder, run, note}  change the note of a run, in its note.txt
                       {path, note}         the same for the run folder at path (Analyze), under the home
    POST /api/run   {folder, run, toml, data, files}  the Run of Prepare: the data files, whole, in data/ of the folder
                                          of the system (never over a different file), the folder of the run made there
                                          with its parameter file and the measurements it uses, then oracle run
    POST /api/mkdir          {path, name}  a new folder in a folder under the home, for the chooser of the pages
    GET  /api/formulas                    the formulas added on the Analyze page (~/.oracle/formulas.json)
    POST /api/formulas  {version, t, formulas}  keep them, unless the file holds a newer list (t, ms)

Safety: it answers only on 127.0.0.1, to a Host that is localhost (no DNS rebinding), sends no CORS header (other sites
cannot read it), and a change (POST, DELETE) needs the header X-Oracle and an Origin of its own (no request forged by
another site). On Linux (a computing server is shared), it answers only to the programs of its own user, as the system
gives the owner of each connection. Files are read only inside the folders kept, or, chosen in the chooser, under the
home (no hidden file).

Updates: it looks at its own code every few seconds, and when Oracle is updated (git pull, pip install -U), it starts
again with the new code, by itself, once that code imports and the requests under way are answered. The runs under
way go on, in their own session.
"""

import datetime
import hashlib
import json
import mimetypes
import shlex
import shutil
import signal
import os
import re
import socket
import subprocess
import sys
import threading
import time
import urllib.parse
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from . import __version__, update

HERE = os.path.dirname(os.path.abspath(__file__))
# The Oracle folder (the folders kept, the log): ~/.oracle, or ORACLE_HOME if given.
HOME = os.path.expanduser(os.environ.get("ORACLE_HOME") or os.path.join("~", ".oracle"))
CONFIG = os.environ.get("ORACLE_SERVE_CONFIG") or os.path.join(HOME, "folders.json")   # the variable: for tests
OLD = os.path.join(sys.prefix, "oracle", "folders.json")                                 # kept in the environment for a while


def migrate():
    """The folders kept in the Python environment before (2026-11-15), taken once into the Oracle folder."""
    if CONFIG != OLD and not os.path.exists(CONFIG) and os.path.exists(OLD) and not os.environ.get("ORACLE_SERVE_CONFIG"):
        os.makedirs(os.path.dirname(CONFIG), exist_ok=True)
        os.replace(OLD, CONFIG)
DEPTH = 3                                    # levels read under a folder: a folder of systems, a system, a run
UNDER_WAY = {"starting", "levenberg-marquardt", "burn-in", "convergence", "collection", "writing results"}
LOCK = threading.Lock()


def site_dir():
    """The pages: site/ of the clone (an editable install), else the copy installed with the package."""
    for d in (os.path.join(os.path.dirname(HERE), "site"), os.path.join(HERE, "site")):
        if os.path.isfile(os.path.join(d, "follow.html")):
            return d
    return None


# ---------- the folders kept ----------

def fid(path):
    return hashlib.sha1(path.encode()).hexdigest()[:10]


def load():
    try:
        with open(CONFIG) as f:
            return [x for x in json.load(f).get("folders", []) if isinstance(x, dict) and x.get("path")]
    except (OSError, ValueError):
        return []


def save(folders):
    os.makedirs(os.path.dirname(CONFIG), exist_ok=True)
    tmp = CONFIG + ".tmp"
    with open(tmp, "w") as f:
        json.dump({"folders": folders}, f, indent=1)
    os.replace(tmp, CONFIG)


FORMULAS = os.path.join(HOME, "formulas.json")   # outside the code: an update of Oracle never touches it
FORMULA_KEYS = ("key", "name", "unit", "formula", "desc")


def load_formulas():
    try:
        with open(FORMULAS) as f:
            d = json.load(f)
        return d if isinstance(d, dict) and isinstance(d.get("formulas"), list) else None
    except (OSError, ValueError):
        return None


def save_formulas(data):
    """Keep the formulas of the Analyze page, as strings only, unless the file already holds a newer list: a page
    left open since yesterday must not undo what another one did. The answer is the list kept."""
    items = data.get("formulas")
    if not isinstance(items, list) or len(items) > 500:
        raise ValueError("A list of at most 500 formulas is expected.")
    clean = []
    for x in items:
        if not isinstance(x, dict) or not str(x.get("key", "")) or not str(x.get("formula", "")):
            raise ValueError("Each formula needs a key and a formula.")
        y = {k: str(x.get(k) or "")[:8000] for k in FORMULA_KEYS}
        clean.append(y)
    try:
        t = int(data.get("t") or 0)
    except (TypeError, ValueError):
        t = 0
    new = dict(version=1, t=t, formulas=clean)
    with LOCK:
        old = load_formulas()
        if old and int(old.get("t") or 0) > t:
            return dict(old, stale=True)
        os.makedirs(HOME, exist_ok=True)
        tmp = FORMULAS + ".tmp"
        with open(tmp, "w") as f:
            json.dump(new, f, indent=1, ensure_ascii=False)
        os.replace(tmp, FORMULAS)
    return new


def public(x):
    p = x["path"]
    return dict(id=fid(p), path=p, name=os.path.basename(p.rstrip(os.sep)) or p, open=x.get("open", True), closed=x.get("closed", []), ok=os.path.isdir(p))


def has_runs(path):
    """A run where Follow looks for them: the folder itself, the runs of a system, or the runs of a folder of systems
    (a status.json at most 2 folders down). Nothing is read in the folders macOS protects."""
    if os.path.isfile(os.path.join(path, "status.json")):
        return True
    try:
        for a in os.scandir(path):
            if a.name.startswith(".") or not a.is_dir() or protected(a.path):
                continue
            if os.path.isfile(os.path.join(a.path, "status.json")):
                return True
            try:
                if any(not b.name.startswith(".") and b.is_dir() and os.path.isfile(os.path.join(b.path, "status.json"))
                       for b in os.scandir(a.path)):
                    return True
            except OSError:
                pass
    except OSError:
        pass
    return False


def add_folder(path, need_runs=False):
    path = os.path.realpath(os.path.expanduser(path.strip()))
    if not os.path.isdir(path):
        raise ValueError(f"{path} is not a folder on this computer.")
    if need_runs and not has_runs(path):
        raise ValueError(f"No run in {os.path.basename(path)}, nothing to follow there. Add the folder of a system, or a folder of systems.")
    with LOCK:
        folders = [x for x in load() if x["path"] != path]
        folders.insert(0, dict(path=path, open=True))                # the last added on top
        save(folders)
    return public(folders[0])


def find(folder_id):
    for x in load():
        if fid(x["path"]) == folder_id:
            return x
    return None


def inside(root, rel):
    """The file rel under root, or None if it would leave root."""
    full = os.path.realpath(os.path.join(root, rel))
    return full if full == root or full.startswith(root + os.sep) else None


def listing(root):
    out = []
    for d, dirs, files in os.walk(root):
        rel = os.path.relpath(d, root)
        depth = 0 if rel == "." else rel.count(os.sep) + 1
        dirs[:] = [x for x in dirs if not x.startswith(".")] if depth < DEPTH else []
        for f in files:
            if f.startswith("."):
                continue
            p = os.path.join(d, f)
            try:
                st = os.stat(p)
            except OSError:
                continue
            out.append(dict(path=f if rel == "." else os.path.join(rel, f).replace(os.sep, "/"), size=st.st_size, mtime=st.st_mtime))
    return out


# Folders that macOS protects (it asks the user before a program reads them): never looked into unless chosen
PROTECTED = {"Desktop", "Documents", "Downloads", "Library", "Movies", "Music", "Pictures", "Public"}


def protected(path):
    home = os.path.expanduser("~")
    rel = os.path.relpath(path, home)
    return sys.platform == "darwin" and not rel.startswith("..") and rel.split(os.sep)[0] in PROTECTED | {"Library"}


def run_state(folder):
    """The phase of a run folder (from its status.json), or None if it is not a run."""
    try:
        with open(os.path.join(folder, "status.json")) as f:
            return json.load(f).get("phase") or "unknown"
    except (OSError, ValueError):
        return None


def browse(path, files=False, runs=False):
    """What `path` holds, for the chooser of the pages, as in a file chooser: its folders (with the runs they hold, or
    the state of a run), and its files when asked. Only names, sizes and dates; nothing is read in the folders macOS protects,
    so that it asks nothing the user did not open."""
    path = os.path.realpath(os.path.expanduser(path or "~"))
    if not os.path.isdir(path):
        raise ValueError(f"{path} is not a folder on this computer.")
    dirs, fl = [], []
    try:
        for e in sorted(os.scandir(path), key=lambda e: e.name.lower()):
            if e.name.startswith("."):
                continue
            if e.is_dir(follow_symlinks=True):
                d = dict(name=e.name, runs=0, run=None, protected=protected(e.path))
                if not d["protected"]:
                    d["run"] = run_state(e.path)
                    if not d["run"]:
                        try:
                            d["runs"] = sum(1 for x in os.scandir(e.path) if x.is_dir() and os.path.isfile(os.path.join(x.path, "status.json")))
                        except OSError:
                            pass
                dirs.append(d)
            elif files and e.is_file(follow_symlinks=True):
                fl.append(dict(name=e.name, size=e.stat().st_size, mtime=e.stat().st_mtime))   # mtime: Analyze reads again what changed
    except PermissionError:
        raise ValueError(f"{path} cannot be read (macOS may ask to allow access to it).")
    parent = os.path.dirname(path)
    return dict(path=path, parent=parent if parent != path else None, home=os.path.expanduser("~"), dirs=dirs,
                files=fl, run=run_state(path), protected=protected(path),
                has_runs=has_runs(path) if runs and not protected(path) else None)


def chosen(path):
    """A file chosen in the chooser: under the home, not hidden. Its full path, or ValueError."""
    home = os.path.realpath(os.path.expanduser("~"))
    full = os.path.realpath(os.path.expanduser(path or ""))
    rel = os.path.relpath(full, home)
    if rel.startswith("..") or any(x.startswith(".") for x in rel.split(os.sep)) or not os.path.isfile(full):
        raise ValueError("No such file in your home folder.")
    return full


SAFE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9 ._+()-]*$")
PARAMS = "parameters.toml"                                            # the parameter file of a run (translate.PARAMS)
RUN = re.compile(r"^(?!\.+$)[A-Za-z0-9._-]+$")                       # a run name, as Prepare takes it (prepare.js, nameProblem)


def write_new(path, text):
    """Write a file that must not change: left as it is if it holds the same text, refused if it holds another."""
    if os.path.exists(path):
        with open(path, encoding="utf-8", errors="replace", newline="") as f:
            if f.read().lstrip("\ufeff") != text.lstrip("\ufeff"):
                raise ValueError(f"{os.path.basename(path)} already exists in {os.path.dirname(path)}, with other contents. Rename one of them.")
        return
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(text)


def start_run(folder, run, toml, data, files):
    """The Run of Prepare, in the folder of the system: the data files, whole, in its data/ folder (never over a
    different file), then the folder of the run, new, with its parameter file and the measurements it uses (copies,
    each saying where it comes from), then oracle run on it, in the background. The folder of the system is added to
    Follow when no folder kept holds it."""
    folder = os.path.realpath(os.path.expanduser(folder or ""))
    if not os.path.isdir(folder):
        raise ValueError(f"{folder} is not a folder on this computer.")
    if not os.access(folder, os.W_OK):
        raise ValueError(f"{folder} cannot be written.")
    if not RUN.match(run or ""):
        raise ValueError(f"{run!r} cannot be the name of a run. It takes letters, digits, dots, dashes and underscores only.")
    todo = [(str(f.get("name", "")), f.get("text", "")) for f in list(data) + list(files)]
    for name, text in todo + [(PARAMS, toml)]:
        if not SAFE.match(name) or not isinstance(text, str):
            raise ValueError(f"{name!r} cannot be a file name here.")
    here = os.path.join(folder, run)
    if os.path.exists(here):
        raise ValueError(f"{run} already exists in {folder}. Give the run another name.")
    if data:
        os.makedirs(os.path.join(folder, "data"), exist_ok=True)
        for f in data:
            write_new(os.path.join(folder, "data", str(f["name"])), f["text"])
    os.makedirs(here)
    try:
        write_new(os.path.join(here, PARAMS), toml)
        for f in files:
            write_new(os.path.join(here, str(f["name"])), f["text"])
    except (OSError, ValueError):                                     # a disk full: no run half written is left
        shutil.rmtree(here, ignore_errors=True)
        raise
    kept = [os.path.realpath(x["path"]) for x in load()]
    if not any(folder == k or folder.startswith(k + os.sep) for k in kept):
        add_folder(folder)
    log = open(os.path.join(here, "log.txt"), "a")                    # what oracle run itself says: in the log of the run
    pkg = os.path.dirname(HERE)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [pkg, os.environ.get("PYTHONPATH")])))
    background([sys.executable, "-m", "oracle", "run", os.path.join(here, PARAMS), "--foreground"], cwd=here, env=env, log=log)
    return dict(started=True, folder=folder, run=here)


def make_dir(path, name):
    """A new folder `name` in `path`, under the home (the chooser of the pages)."""
    home = os.path.realpath(os.path.expanduser("~"))
    path = os.path.realpath(os.path.expanduser(path or ""))
    if not (path == home or path.startswith(home + os.sep)) or not os.path.isdir(path):
        raise ValueError("A new folder goes in a folder of your home.")
    name = (name or "").strip()
    if not SAFE.match(name):
        raise ValueError(f"{name!r} cannot be a folder name: letters, digits, spaces, dots, dashes and underscores.")
    full = os.path.join(path, name)
    if os.path.exists(full):
        raise ValueError(f"{name} already exists here.")
    os.mkdir(full)
    return dict(path=full)


GAIA_EPOCH = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+{}"
              "&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&RELEASE=Gaia+DR4")
GAIA_CACHE = {}                                   # source_id -> the CSV of the archive, for the download that follows


def gaia_epoch(source_id):
    """The epoch astrometry of a Gaia DR4 source, as the archive gives it (the pages cannot ask the archive themselves,
    it allows no other site). An unknown source gives an empty answer; an empty or odd answer is not taken as final."""
    import urllib.request
    import urllib.error
    if not re.fullmatch(r"\d{1,20}", source_id or ""):
        raise ValueError("A source_id is a number.")
    if source_id not in GAIA_CACHE:
        try:
            with urllib.request.urlopen(GAIA_EPOCH.format(source_id), timeout=60) as r:
                text = r.read().decode("utf-8")
        except urllib.error.HTTPError as e:
            return dict(error=f"the archive answered {e.code}")
        except (urllib.error.URLError, OSError) as e:
            return dict(error="the archive cannot be reached" + (f" ({e.reason})" if getattr(e, "reason", None) else ""))
        if text.strip() and not text.startswith("solution_id,"):
            return dict(error="the archive gave an answer that is not a file of epoch astrometry")
        if not text.strip():                          # unknown, or a failure of the archive: asked again next time
            return dict(source_id=source_id, transits=0)
        GAIA_CACHE[source_id] = text
    text = GAIA_CACHE[source_id]
    return dict(source_id=source_id, transits=sum(1 for line in text.splitlines()[1:] if line.strip()), csv=text)


def find_named(name):
    """The folders of that name under the home: Spotlight on macOS (instant), else a walk of a few levels."""
    name = os.path.basename(name.strip())
    home = os.path.expanduser("~")
    found = []
    if not name:
        return found
    if sys.platform == "darwin":
        q = f'kMDItemFSName == "{name}" && kMDItemContentType == "public.folder"'
        try:
            out = subprocess.run(["mdfind", "-onlyin", home, q], capture_output=True, text=True, timeout=5).stdout
            found = [p for p in out.splitlines() if p and "/." not in p and "/Library/" not in p]
        except (OSError, subprocess.SubprocessError):
            pass
    if not found:
        t0 = time.time()
        for d, dirs, _ in os.walk(home):
            dirs[:] = [x for x in dirs if not x.startswith(".") and not protected(os.path.join(d, x))]
            if d[len(home):].count(os.sep) >= 5:
                dirs[:] = []
            if os.path.basename(d) == name:
                found.append(d)
            if time.time() - t0 > 3:
                break
    return sorted(found)[:20]


def background(cmd, cwd, env, log):
    """oracle run in the background, in its own session (it outlives oracle serve); waited for by a thread, so that it
    leaves no zombie process once it ends."""
    p = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                         start_new_session=True)
    threading.Thread(target=p.wait, daemon=True).start()
    return p


def moment(text):
    """The time of a status.json, in seconds: with its time zone, or the local time of the older versions."""
    return datetime.datetime.fromisoformat(text or "").timestamp()


def continue_run(root, run):
    """Start `oracle continue` on a run folder, in the background, as from a terminal in the folder of its system."""
    folder = inside(root, run)
    if not folder or not any(os.path.isfile(os.path.join(folder, n)) for n in ("work/dump.dat", "dump.dat")):
        raise ValueError("This run has no dump.dat to continue from.")
    try:
        with open(os.path.join(folder, "status.json")) as f:
            st = json.load(f)
        if st.get("phase") in UNDER_WAY and time.time() - moment(st.get("updated")) < 120:
            raise ValueError("This run is still under way.")
    except (OSError, ValueError, TypeError, OverflowError) as e:
        if "under way" in str(e):
            raise
    log = open(os.path.join(folder, "log.txt"), "a")                  # what oracle run itself says: in the log of the run
    pkg = os.path.dirname(HERE)                                      # this oracle, also when it is not installed
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [pkg, os.environ.get("PYTHONPATH")])))
    background([sys.executable, "-m", "oracle", "continue", folder, "--foreground"], cwd=os.path.dirname(folder), env=env,
                     log=log)
    return dict(started=True)


def stop_run(root, run):
    """Stop a run under way on this computer, as Ctrl-C would: SIGTERM to its oracle run, which stops the Fortran and
    leaves the run ready to continue from its last save."""
    folder = inside(root, run)
    try:
        with open(os.path.join(folder, "status.json")) as f:
            st = json.load(f)
    except (OSError, ValueError, TypeError):
        raise ValueError("This run cannot be read.")
    if st.get("phase") not in UNDER_WAY:
        raise ValueError("This run is not under way.")
    if st.get("host") != socket.gethostname():
        raise ValueError(f"This run goes on {st.get('host')}. Stop it there.")
    pid = st.get("oracle_pid")
    if not pid:
        raise ValueError("This run was started by an older oracle. Stop it with Ctrl-C in its terminal.")
    try:                                                              # still this oracle run, not another program since
        cmd = subprocess.run(["ps", "-p", str(int(pid)), "-o", "command="], capture_output=True, text=True, timeout=5).stdout
    except (OSError, subprocess.SubprocessError, ValueError):
        cmd = ""
    if not re.search(r"\boracle (run|continue)\b", cmd):         # a run started, or continued, by oracle
        raise ValueError("This run no longer runs.")
    os.kill(int(pid), signal.SIGTERM)
    return dict(stopped=True)


def desktop():
    """Whether this computer has a screen to open a folder on: a Mac, Windows (WSL), a Linux with a display. A
    computing server reached through an SSH tunnel has none: Follow then shows no Open its folder."""
    if sys.platform in ("darwin", "win32"):
        return True
    if sys.platform.startswith("linux"):
        return in_wsl() or bool(os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))
    return False


def open_folder(root, run):
    """The folder of a run in the file manager of this computer (Finder, the Explorer of Windows under WSL, else the one
    of the desktop). On a server reached through an SSH tunnel there is none: said so."""
    folder = inside(root, run)
    if not folder or not os.path.isdir(folder):                      # out of the folder kept, or gone
        raise ValueError("This folder is no longer there.")
    try:
        if sys.platform == "darwin":
            cmd = ["open", folder]
        elif sys.platform.startswith("linux") and in_wsl():
            cmd = ["explorer.exe", subprocess.run(["wslpath", "-w", folder], capture_output=True, text=True, check=True).stdout.strip()]
        elif sys.platform.startswith("linux"):
            cmd = ["xdg-open", folder]
        elif sys.platform == "win32":
            os.startfile(folder)                                     # noqa: the Windows way
            return dict(opened=True)
        else:
            raise OSError
        done = subprocess.run(cmd, capture_output=True, timeout=10)
        if done.returncode and not (cmd[0] == "explorer.exe"):        # explorer.exe answers 1 even when it opens
            raise OSError
    except (OSError, subprocess.SubprocessError):
        raise ValueError(f"No file manager to open it on {socket.gethostname()}. It is {folder}.")
    return dict(opened=True)


def note_run(root, run, note):
    """The note of a run, changed after its start: in its note.txt, where oracle run puts the note of the parameter file
    (empty: none). A run made before note.txt has its note in status.json: taken out of it, unless a run of that time
    still writes it (then an empty note.txt says there is none)."""
    folder = inside(root, run)
    if not folder or not os.path.isfile(os.path.join(folder, "status.json")):
        raise ValueError("This folder is no longer a run.")
    note = str(note).strip()
    if len(note) > 4000:
        raise ValueError("The note is too long (4000 characters at most).")
    path, status = os.path.join(folder, "note.txt"), os.path.join(folder, "status.json")
    with open(status) as f:
        st = json.load(f)
    try:
        fresh = time.time() - moment(st.get("updated")) < 120
    except (ValueError, TypeError, OverflowError):
        fresh = False
    written = st.get("phase") in UNDER_WAY and fresh                 # by an oracle run: status.json is its own
    if "note" in st and not written:                                 # a run made before note.txt
        del st["note"]
        with open(status + ".tmp", "w") as f:
            json.dump(st, f, indent=1)
        os.replace(status + ".tmp", status)
    if note or ("note" in st and written):
        with open(path + ".tmp", "w", encoding="utf-8") as f:
            f.write(note + "\n" if note else "")
        os.replace(path + ".tmp", path)
    elif os.path.exists(path):
        os.remove(path)
    return dict(note=note)


def trash_run(root, run):
    """Move the folder of a run to the Trash of this computer, where it can be put back. Only a run (status.json), never
    the folder kept itself. A run under way on this computer is stopped first. No Trash (a computing server): refused,
    nothing is deleted."""
    folder = inside(root, run)
    if not folder or folder == root or not os.path.isdir(folder):
        raise ValueError("This folder is no longer there.")
    try:
        with open(os.path.join(folder, "status.json")) as f:
            st = json.load(f)
    except (OSError, ValueError):
        raise ValueError("This folder is not a run.")
    try:
        fresh = time.time() - moment(st.get("updated")) < 120
    except (ValueError, TypeError, OverflowError):
        fresh = False
    if st.get("phase") in UNDER_WAY and fresh:                        # it wrote within 2 min: it runs, stopped first
        stop_run(root, run)                                           # refuses a run of another computer
        pid, t = int(st["oracle_pid"]), time.time()
        while time.time() - t < 40:                                   # oracle run waits 25 s at most for the Fortran
            try:
                os.kill(pid, 0)
            except ProcessLookupError:
                break
            except PermissionError:
                break
            time.sleep(0.5)
        else:
            raise ValueError("The run did not stop. Nothing was deleted.")
    try:
        if sys.platform == "darwin" and os.path.exists("/usr/bin/trash"):
            done = subprocess.run(["/usr/bin/trash", folder], capture_output=True, timeout=30)
        elif sys.platform.startswith("linux") and not in_wsl() and shutil.which("gio"):
            done = subprocess.run(["gio", "trash", folder], capture_output=True, timeout=30)
        elif sys.platform == "darwin":                                # an older macOS: its Trash folder
            bin_ = os.path.expanduser("~/.Trash")
            dest, k = os.path.join(bin_, os.path.basename(folder)), 1
            while os.path.exists(dest):
                k += 1
                dest = os.path.join(bin_, f"{os.path.basename(folder)} {k}")
            shutil.move(folder, dest)
            return dict(trashed=True)
        else:
            raise OSError
        if done.returncode:
            raise OSError
    except (OSError, subprocess.SubprocessError):
        raise ValueError(f"No Trash to move it to on {socket.gethostname()}. Nothing was deleted. It is {folder}.")
    return dict(trashed=True)


# ---------- HTTP ----------

BODY_MAX = 256 << 20                                                # bytes of a request: data files, with room to spare


def peer_uid(port, server_port, tables=("/proc/net/tcp", "/proc/net/tcp6")):
    """The user whose program holds the other end of a connection from 127.0.0.1:port to this server (Linux), or None.
    Only a connection still held by a program counts: once closed, the system gives it to nobody (uid 0)."""
    for table in tables:
        try:
            with open(table) as f:
                rows = f.read().splitlines()[1:]
        except OSError:
            continue
        for row in rows:
            c = row.split()
            try:
                here, there = int(c[1].rsplit(":", 1)[1], 16), int(c[2].rsplit(":", 1)[1], 16)
                # 0100007F: 127.0.0.1 as it is stored, alone or mapped in IPv6
                if (here == port and there == server_port and c[1].rsplit(":", 1)[0].endswith("0100007F")
                        and c[3] in ("01", "08") and c[9] != "0"):
                    return int(c[7])
            except (IndexError, ValueError):
                continue
    return None


class Handler(BaseHTTPRequestHandler):
    server_version = f"oracle-serve/{__version__}"

    def log_message(self, fmt, *args):                               # quiet: only errors are said
        pass

    def allowed(self):
        host = (self.headers.get("Host") or "").rsplit(":", 1)[0].strip("[]")
        if host not in ("localhost", "127.0.0.1", "::1"):
            self.send_error(403, "Host not allowed")
            return False
        return True

    def mine(self):
        """Whether the program that asks is one of this user (or root). On Linux only, and not under WSL, a computer of
        one person, whose browser is in Windows, where the system cannot name it."""
        if not sys.platform.startswith("linux") or in_wsl():
            return True
        uid = peer_uid(self.client_address[1], self.server.server_address[1])
        if uid in (os.getuid(), 0):
            return True
        self.send_error(403, "This oracle serve belongs to another user")
        return False

    def same_origin(self):
        """A change comes from the pages of Oracle: X-Oracle, which a page of another site cannot send without asking
        first (and this server never says yes), and an Origin on this computer. Any port: through an SSH tunnel the
        browser sees the port of the laptop, not this one (oracle open <server>)."""
        origin = self.headers.get("Origin")
        local = re.fullmatch(r"http://(localhost|127\.0\.0\.1|\[::1\])(:\d+)?", origin or "")
        if self.headers.get("X-Oracle") != "1" or (origin and not local):
            self.send_error(403, "Changes come from the Oracle pages only")
            return False
        return True

    def reply(self, obj, code=200):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def body(self):
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            n = -1
        if not 0 <= n <= BODY_MAX:
            self.close_connection = True
            raise ValueError("This request is too large." if n > BODY_MAX else "This request cannot be read.")
        try:
            data = json.loads(self.rfile.read(n) or b"{}")
        except ValueError:
            raise ValueError("This request cannot be read.")
        if not isinstance(data, dict):
            raise ValueError("This request cannot be read.")
        return data

    def failed(self, e):
        """An error of the disk (a folder that cannot be written, a disk full) or of a request: said, never a connection cut."""
        self.reply(dict(error=f"{e.strerror}: {e.filename}" if isinstance(e, OSError) and e.strerror and e.filename else str(e) or type(e).__name__),
                   400 if isinstance(e, ValueError) else 500)

    def do_GET(self):
        if not self.allowed():
            return
        u = urllib.parse.urlparse(self.path)
        q = dict(urllib.parse.parse_qsl(u.query))
        if u.path == "/api/hello":
            return self.reply(dict(oracle=__version__, host=socket.gethostname(), desktop=desktop(), user=me()))
        if u.path.startswith("/api/") and not self.mine():            # the pages hold nothing private, hello neither
            return
        try:
            return self.get(u, q)
        except (BrokenPipeError, ConnectionResetError):              # the page went away
            return
        except (OSError, ValueError) as e:
            return self.failed(e)

    def get(self, u, q):
        if u.path == "/api/update":                                   # a newer Oracle, and the update under way
            return self.reply(dict(update.check(), **update.state()))
        if u.path == "/api/login":
            return self.reply(dict(login=installed(), can=can_login()))
        if u.path == "/api/formulas":
            return self.reply(load_formulas() or dict(version=1, t=0, formulas=[], none=True))
        if u.path == "/api/folders":
            return self.reply([public(x) for x in load()])
        if u.path in ("/api/browse", "/api/find", "/api/gaia") and self.headers.get("X-Oracle") != "1":
            return self.send_error(403, "From the Oracle pages only")
        if u.path == "/api/browse":
            try:
                return self.reply(browse(q.get("path", ""), q.get("files") == "1", q.get("runs") == "1"))
            except ValueError as e:
                return self.reply(dict(error=str(e)), 400)
        if u.path == "/api/read":                                     # a file chosen in the chooser
            if self.headers.get("X-Oracle") != "1":
                return self.send_error(403, "From the Oracle pages only")
            try:
                return self.send_file(chosen(q.get("path", "")), "application/octet-stream", store=False)
            except ValueError as e:
                return self.reply(dict(error=str(e)), 404)
        if u.path == "/api/find":
            return self.reply(dict(paths=find_named(q.get("name", ""))))
        if u.path == "/api/gaia":                                     # the epoch astrometry of a Gaia DR4 source
            return self.reply(gaia_epoch(q.get("source_id", "")))
        if u.path in ("/api/list", "/api/file"):
            x = find(q.get("folder", ""))
            if not x or not os.path.isdir(x["path"]):
                return self.reply(dict(error="This folder can no longer be read."), 404)
            root = os.path.realpath(x["path"])
            if u.path == "/api/list":
                return self.reply(dict(files=listing(root)))
            full = inside(root, q.get("path", ""))
            if not full or not os.path.isfile(full):
                return self.reply(dict(error="No such file."), 404)
            return self.send_file(full, "application/octet-stream", store=False)
        return self.static(u.path)

    def do_POST(self):
        if not (self.allowed() and self.same_origin() and self.mine()):
            return
        u = urllib.parse.urlparse(self.path)
        try:
            data = self.body()
            if u.path == "/api/folders":
                return self.reply(add_folder(str(data.get("path", "")), need_runs=True))
            if u.path.startswith("/api/folders/"):
                with LOCK:
                    folders = load()
                    for x in folders:
                        if fid(x["path"]) == u.path.rsplit("/", 1)[1]:
                            if "open" in data:
                                x["open"] = bool(data.get("open"))
                            if "closed" in data:                     # the systems folded in its zone
                                x["closed"] = [str(y) for y in data.get("closed") or []][:500]
                    save(folders)
                return self.reply(dict(ok=True))
            if u.path == "/api/continue":
                x = find(str(data.get("folder", "")))
                if not x:
                    raise ValueError("This folder is no longer kept.")
                return self.reply(continue_run(os.path.realpath(x["path"]), str(data.get("run", ""))))
            if u.path == "/api/stop":
                x = find(str(data.get("folder", "")))
                if not x:
                    raise ValueError("This folder is no longer kept.")
                return self.reply(stop_run(os.path.realpath(x["path"]), str(data.get("run", ""))))
            if u.path == "/api/open":
                x = find(str(data.get("folder", "")))
                if not x:
                    raise ValueError("This folder is no longer kept.")
                return self.reply(open_folder(os.path.realpath(x["path"]), str(data.get("run", ""))))
            if u.path == "/api/trash":
                x = find(str(data.get("folder", "")))
                if not x:
                    raise ValueError("This folder is no longer kept.")
                return self.reply(trash_run(os.path.realpath(x["path"]), str(data.get("run", ""))))
            if u.path == "/api/note" and data.get("path"):                # the run whose results Analyze shows
                run = os.path.dirname(chosen(os.path.join(str(data["path"]), "status.json")))
                return self.reply(note_run(os.path.dirname(run), os.path.basename(run), data.get("note", "")))
            if u.path == "/api/note":
                x = find(str(data.get("folder", "")))
                if not x:
                    raise ValueError("This folder is no longer kept.")
                return self.reply(note_run(os.path.realpath(x["path"]), str(data.get("run", "")), data.get("note", "")))
            if u.path == "/api/run":
                return self.reply(start_run(str(data.get("folder", "")), str(data.get("run", "")), data.get("toml", ""),
                                            data.get("data") or [], data.get("files") or []))
            if u.path == "/api/update":
                return self.reply(update.start())
            if u.path == "/api/login":
                return self.reply(login_later())
            if u.path == "/api/formulas":
                return self.reply(save_formulas(data))
            if u.path == "/api/mkdir":
                return self.reply(make_dir(str(data.get("path", "")), str(data.get("name", ""))))
        except (BrokenPipeError, ConnectionResetError):              # the page went away
            return
        except (OSError, ValueError, TypeError, AttributeError, KeyError) as e:   # the disk, or a request of the wrong form
            return self.failed(e)
        self.send_error(404)

    def do_DELETE(self):
        if not (self.allowed() and self.same_origin() and self.mine()):
            return
        u = urllib.parse.urlparse(self.path)
        if u.path.startswith("/api/folders/"):
            try:
                with LOCK:
                    save([x for x in load() if fid(x["path"]) != u.path.rsplit("/", 1)[1]])
            except OSError as e:
                return self.failed(e)
            return self.reply(dict(ok=True))
        self.send_error(404)

    def static(self, path):
        root = self.server.site
        if not root:
            return self.send_error(404, "The pages of the site are not installed")
        rel = urllib.parse.unquote(path).lstrip("/") or "index.html"
        if rel.endswith("/"):
            rel += "index.html"
        # the path asked must stay in the site (no ..); the links of the site itself are followed
        full = os.path.normpath(os.path.join(root, rel))
        if not full.startswith(os.path.normpath(root) + os.sep) or not os.path.isfile(full):
            return self.send_error(404)
        kind = mimetypes.guess_type(full)[0] or "application/octet-stream"
        if kind.startswith("text/") or kind in ("application/javascript", "application/json"):
            kind += "; charset=utf-8"
        self.send_file(full, kind)

    def send_file(self, full, kind, store=True):
        with open(full, "rb") as f:                                   # unreadable: said by get()
            data = f.read()
        self.send_response(200)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Cache-Control", "no-cache" if store else "no-store")
        self.end_headers()
        self.wfile.write(data)


# ---------- started by the system ----------
# macOS: a launchd agent (~/Library/LaunchAgents); Linux: a systemd user service; Windows (WSL): a script in the Startup
# folder of Windows, which starts WSL in the background with oracle serve in it (WSL only runs when something starts it).
# Started at each login; its messages go to serve.log in the Oracle folder.
# the requests under way, waited for before starting again (a Run of Prepare is not cut in the middle of its files)
BUSY = {"n": 0}
IDLE = threading.Condition()


def counted(method):
    def run(self):
        with IDLE:
            BUSY["n"] += 1
        try:
            return method(self)
        finally:
            with IDLE:
                BUSY["n"] -= 1
                IDLE.notify_all()
    return run


for _m in ("do_GET", "do_POST", "do_DELETE"):
    setattr(Handler, _m, counted(getattr(Handler, _m)))


def wait_idle(limit=60.0):
    """Until no request is under way (at most `limit` seconds)."""
    with IDLE:
        IDLE.wait_for(lambda: BUSY["n"] == 0, timeout=limit)


LABEL = "org.oracle.serve"
AGENT = os.path.join(os.path.expanduser("~"), "Library", "LaunchAgents", LABEL + ".plist")
UNIT = os.path.join(os.path.expanduser("~"), ".config", "systemd", "user", "oracle-serve.service")
LOG = os.path.join(HOME, "serve.log")
PORT = os.path.join(HOME, "serve.port")              # the port of the one running, for oracle open
CHOSEN = os.path.join(HOME, "port")                  # the port chosen once (--port, or a free one found), else 8765
PID = os.path.join(HOME, "serve.pid")
STARTUP_NAME = "Oracle serve.vbs"


def in_wsl():
    if os.environ.get("WSL_DISTRO_NAME"):
        return True
    try:
        with open("/proc/version") as f:
            return "microsoft" in f.read().lower()
    except OSError:
        return False


def windows_startup():
    """The Startup folder of the Windows user, as a WSL path."""
    appdata = subprocess.run(["cmd.exe", "/c", "echo %APPDATA%"], capture_output=True, text=True).stdout.strip()
    if not appdata or "%" in appdata:
        raise OSError("the Windows folders cannot be read from WSL")
    win = appdata + r"\Microsoft\Windows\Start Menu\Programs\Startup"
    return subprocess.run(["wslpath", "-u", win], capture_output=True, text=True, check=True).stdout.strip()


def stop_running():
    """Stop the oracle serve started in the background, if any (its pid is in serve.pid of the Oracle folder)."""
    try:
        with open(PID) as f:
            os.kill(int(f.read().strip()), 15)
    except (OSError, ValueError):
        pass


def command():
    """How to start this oracle: this Python, this package (an editable install too)."""
    return [sys.executable, "-m", "oracle", "serve", "start", "--foreground"]   # on the port chosen (--port)


def install():
    port = chosen_port()
    stop_by_hand()                                    # one started by hand would hold the port of the one of the system
    os.makedirs(os.path.dirname(LOG), exist_ok=True)
    pkg = os.path.dirname(HERE)
    home = os.environ.get("ORACLE_HOME")                             # kept by the service when set
    home_env = f"<key>ORACLE_HOME</key><string>{home}</string>" if home else ""
    if sys.platform == "darwin":
        args = "".join(f"\n    <string>{a}</string>" for a in command())
        plist = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>{LABEL}</string>
  <key>ProgramArguments</key>
  <array>{args}
  </array>
  <key>EnvironmentVariables</key>
  <dict><key>PYTHONPATH</key><string>{pkg}</string>{home_env}</dict>
  <key>WorkingDirectory</key><string>{os.path.expanduser("~")}</string>
  <key>RunAtLoad</key><true/>
  <key>KeepAlive</key><true/>
  <key>StandardOutPath</key><string>{LOG}</string>
  <key>StandardErrorPath</key><string>{LOG}</string>
</dict>
</plist>
"""
        os.makedirs(os.path.dirname(AGENT), exist_ok=True)
        uid = str(os.getuid())
        subprocess.run(["launchctl", "bootout", f"gui/{uid}/{LABEL}"], capture_output=True)   # an older one
        with open(AGENT, "w") as f:
            f.write(plist)
        done = subprocess.run(["launchctl", "bootstrap", f"gui/{uid}", AGENT], capture_output=True, text=True)
        if done.returncode:
            os.remove(AGENT)                              # refused: not to be taken as installed
            print(f"oracle: the system did not start it ({done.stderr.strip()}).")
            return 1
    elif sys.platform.startswith("linux") and in_wsl():
        # at each Windows login: WSL started without a window (Run ..., 0), oracle serve in it, its messages in the log
        inner = f"PYTHONPATH={shlex.quote(pkg)} {'ORACLE_HOME=' + shlex.quote(home) + ' ' if home else ''}exec {shlex.join(command())} >> {shlex.quote(LOG)} 2>&1"
        distro = os.environ.get("WSL_DISTRO_NAME", "")
        run = f'wsl.exe {"-d " + distro + " " if distro else ""}-- sh -c "{inner}"'
        vbs = ("' Oracle serve: started at each Windows login, in WSL, without a window (oracle serve stop --login removes it)\r\n"
               f'CreateObject("WScript.Shell").Run "{run.replace(chr(34), chr(34) * 2)}", 0, False\r\n')
        try:
            folder = windows_startup()
        except (OSError, subprocess.CalledProcessError) as e:
            print(f"oracle: {e}. Start oracle serve by hand in WSL.")
            return 1
        with open(os.path.join(folder, STARTUP_NAME), "w", newline="") as f:
            f.write(vbs)
        stop_running()                                              # and started now, in the background
        subprocess.Popen(["sh", "-c", inner], start_new_session=True, stdin=subprocess.DEVNULL)
    elif sys.platform.startswith("linux"):
        os.makedirs(os.path.dirname(UNIT), exist_ok=True)
        with open(UNIT, "w") as f:
            f.write(f"""[Unit]
Description=Oracle serve: the site and the runs of your folders, on this computer

[Service]
ExecStart={" ".join(command())}
Environment=PYTHONPATH={pkg}
{"Environment=ORACLE_HOME=" + home if home else ""}
Restart=on-failure
StandardOutput=append:{LOG}
StandardError=append:{LOG}

[Install]
WantedBy=default.target
""")
        for c in (["daemon-reload"], ["enable", "--now", "oracle-serve.service"]):
            if subprocess.run(["systemctl", "--user", *c]).returncode:
                if os.path.exists(UNIT):
                    os.remove(UNIT)                       # refused: not to be taken as installed
                print("oracle: systemd did not start it.")
                return 1
    else:
        print("oracle: oracle serve start --login works on macOS, Linux and Windows through WSL (run it in WSL).")
        return 1
    print(f"oracle serve: started now and at each login, in the background, on http://localhost:{port}/ (oracle open "
          f"opens it).\n  Its log is {LOG}. oracle serve stop --login undoes it.")
    return 0


def installed():
    """Started by the system already (macOS, Linux, WSL)."""
    if sys.platform == "darwin":
        return os.path.exists(AGENT)
    if sys.platform.startswith("linux") and in_wsl():
        try:
            return os.path.exists(os.path.join(windows_startup(), STARTUP_NAME))
        except (OSError, subprocess.CalledProcessError):
            return False
    return os.path.exists(UNIT)


def can_login():
    """Whether the Follow page offers it: on a computer with a screen (not a server of computation), which can do it."""
    if not desktop():
        return False
    return sys.platform == "darwin" or in_wsl() or os.path.isdir(f"/run/user/{os.getuid()}/systemd")


def login_later():
    """From the page: oracle serve start --login, in its own session since it stops this server to start it again by
    the system. If the system refuses, oracle serve is started again as it was."""
    if installed():
        return dict(started=True)
    if not can_login():
        raise ValueError("This computer cannot start oracle serve at each login.")
    py = shlex.quote(sys.executable)
    pkg = os.path.dirname(HERE)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(x for x in (pkg, os.environ.get("PYTHONPATH")) if x))
    os.makedirs(HOME, exist_ok=True)
    with open(LOG, "a") as log:
        p = subprocess.Popen(["sh", "-c", f"sleep 1; {py} -m oracle serve start --login || exec {py} -m oracle serve start --foreground"],
                             env=env, cwd=os.path.expanduser("~"), stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
    threading.Thread(target=p.wait, daemon=True).start()
    return dict(started=True)


def offer(question="follow your runs from the browser? oracle serve would start at each login, in the background"):
    """Once, at the first oracle run or oracle open in a terminal: offer to start oracle serve at each login. Never in a
    batch job (no terminal), never again after an answer (~/.oracle/asked). True if it was just started so."""
    asked = os.path.join(HOME, "asked")
    if not (sys.stdin.isatty() and sys.stdout.isatty()) or os.path.exists(asked) or installed():
        return
    if not (sys.platform == "darwin" or sys.platform.startswith("linux")):
        return
    try:
        answer = input(f"oracle: {question} [Y/n] ").strip().lower()
    except EOFError:
        return
    os.makedirs(HOME, exist_ok=True)
    with open(asked, "w") as f:
        f.write(answer or "y")
    if answer in ("", "y", "yes", "o", "oui"):
        return install() == 0
    else:
        print("oracle: as you like. oracle serve start --login does it later.")


def uninstall():
    if sys.platform == "darwin":
        subprocess.run(["launchctl", "bootout", f"gui/{os.getuid()}/{LABEL}"], capture_output=True)
        if os.path.exists(AGENT):
            os.remove(AGENT)
    elif sys.platform.startswith("linux") and in_wsl():
        try:
            path = os.path.join(windows_startup(), STARTUP_NAME)
            if os.path.exists(path):
                os.remove(path)
        except (OSError, subprocess.CalledProcessError):
            pass
        stop_running()
    elif sys.platform.startswith("linux"):
        subprocess.run(["systemctl", "--user", "disable", "--now", "oracle-serve.service"], capture_output=True)
        if os.path.exists(UNIT):
            os.remove(UNIT)
    print("oracle serve: no longer started by the system.")
    return 0


def code_stamp():
    """When the code of Oracle last changed: the newest of its Python files (an update rewrites them)."""
    newest = 0.0
    for d, dirs, files in os.walk(HERE):
        dirs[:] = [x for x in dirs if x not in ("__pycache__", "site")]
        for f in files:
            if f.endswith(".py"):
                try:
                    newest = max(newest, os.path.getmtime(os.path.join(d, f)))
                except OSError:
                    pass
    return newest


def imports():
    """The new code imports (no half-written update, no error): only then is it started."""
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [os.path.dirname(HERE), os.environ.get("PYTHONPATH")])))
    done = subprocess.run([sys.executable, "-c", "import oracle.serve, oracle.cli"], env=env, capture_output=True, text=True)
    if done.returncode:
        print("oracle serve: the new code does not import, the running one is kept.\n" + done.stderr.strip()[-800:], flush=True)
    return not done.returncode


def watch(httpd, again, every=3.0):
    """Stop serving when the code changes (and stays so for a moment: an update writes several files), to start again."""
    seen = code_stamp()
    while not again.is_set():
        time.sleep(every)
        now = code_stamp()
        if now != seen:
            time.sleep(every)
            if code_stamp() == now and imports():
                print("oracle serve: Oracle was updated, starting again with the new code.", flush=True)
                again.set()
                httpd.shutdown()
                return
            seen = now if code_stamp() == now else seen


def start_again():
    """The same command, in this process (the same pid for launchd and systemd)."""
    argv = list(getattr(sys, "orig_argv", None) or [sys.executable, "-m", "oracle"] + sys.argv[1:])
    os.execv(sys.executable, [sys.executable] + argv[1:])


DETACHED = "ORACLE_DETACHED"
MARK = "oracle serve: in the background"


def me():
    import getpass
    return getpass.getuser()


def answers(port):
    """Whether an oracle serve of this user answers on this port (on a shared server, another user may run one)."""
    try:
        import urllib.request
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hello", timeout=2) as r:
            d = json.loads(r.read().decode())
        return "oracle" in d and d.get("user", me()) == me()
    except (OSError, ValueError):
        return False


def chosen_port():
    """The port of Oracle on this computer for this user: the one chosen once, else 8765."""
    try:
        with open(CHOSEN) as f:
            return int(f.read().strip())
    except (OSError, ValueError):
        return 8765


def choose_port(port):
    os.makedirs(HOME, exist_ok=True)
    with open(CHOSEN, "w") as f:
        f.write(str(port))


def free(port):
    try:
        with socket.socket() as k:
            k.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)  # as the server does: a port just left is free
            k.bind(("127.0.0.1", port))
        return True
    except OSError:
        return False


def running_port():
    """The port of the oracle serve running on this computer (serve.port, else the chosen one), or None."""
    try:
        with open(PORT) as f:
            port = int(f.read().strip())
        if answers(port):
            return port
    except (OSError, ValueError):
        pass
    port = chosen_port()
    return port if answers(port) else None


def port_here():
    """oracle serve port: the port of the oracle serve of this user, started in the background if none runs; printed
    for oracle open <server>, which asks it through ssh (no terminal there, so not detach())."""
    port = running_port()
    if port is None:
        subprocess.Popen([sys.executable, "-m", "oracle", "serve", "start", "--foreground"],
                         env=dict(os.environ, **{DETACHED: "1"}), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                         stderr=subprocess.DEVNULL, start_new_session=True)
        t = time.time()
        while port is None and time.time() - t < 15:
            time.sleep(0.3)
            port = running_port()
    if port is None:
        print(f"ORACLE-FAILED oracle serve did not start, see {LOG}")
        return 1
    print(f"ORACLE-PORT {port}")
    return 0


def open_app():
    """oracle open: the home page of Oracle in the default browser, as the installed app opens. Starts oracle serve
    in the background if none runs, and offers once to have it at each login."""
    started = can_login() and offer("start oracle serve at each login, in the background? The pages and the app then "
                                    "always find your runs")
    port = running_port()
    t = time.time()
    while started and port is None and time.time() - t < 10:         # the system is starting it
        time.sleep(0.3)
        port = running_port()
    if port is None:
        code = detach(["serve", "start"])
        t = time.time()
        while port is None and time.time() - t < 10:
            time.sleep(0.3)
            port = running_port()
        if port is None:
            return code or 1
    url = f"http://localhost:{port}/"
    webbrowser.open(url)
    print(f"oracle: {url}")
    return 0


def detach(argv):
    """oracle serve from a terminal: the same command again in its own session, so that it outlives the terminal (and
    an ssh session). What it says goes on here until it listens (or fails, a port taken), then the terminal is free."""
    env = dict(os.environ, **{DETACHED: "1"})
    p = subprocess.Popen([sys.executable, "-m", "oracle"] + list(argv) + ["--foreground"], env=env,
                         stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         start_new_session=True)
    for line in p.stdout:
        if line.startswith(MARK):
            print(f"oracle serve: running in the background, also once the terminal is closed. Stop it with "
                  f"oracle serve stop. Its log is {LOG}.")
            return 0
        print(line, end="", flush=True)
    return p.wait()


def hello(port, timeout=0.3):
    """What an oracle serve says on this port of this computer (its version, user...), or None."""
    try:
        import urllib.request
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hello", timeout=timeout) as r:
            d = json.loads(r.read().decode())
        return d if "oracle" in d else None
    except (OSError, ValueError):
        return None


def listing_servers():
    """oracle serve status: yours (running or not, at login or not, its port), and those of the other users of this
    computer that run. They are looked for on the ports Oracle uses (8765 and the next hundred, and the one chosen)."""
    ports = sorted(set(range(8765, 8865)) | {chosen_port()} | ({running_port()} - {None}))
    found = [(p, d) for p in ports for d in [hello(p)] if d]
    mine = [p for p, d in found if d.get("user", me()) == me()]
    port = mine[0] if mine else chosen_port()
    rows = [("you", "running" if mine else "stopped", "yes" if installed() else "no", str(port),
             f"http://localhost:{port}/")]
    rows += [(d.get("user", "?"), "running", "-", str(p), f"http://localhost:{p}/")       # their login: not ours to know
             for p, d in found if d.get("user", me()) != me()]
    rows = [("User", "State", "At login", "Port", "Address")] + rows
    widths = [max(len(r[k]) for r in rows) for k in range(5)]
    for r in rows:
        print("  " + "   ".join(c.ljust(w) for c, w in zip(r, widths)).rstrip())
    return 0


def stop_by_hand():
    """Stop the oracle serve of serve.pid (one started by hand, or under WSL), and wait until its port is free."""
    try:
        with open(PID) as f:
            pid = int(f.read().strip())
        cmd = subprocess.run(["ps", "-p", str(pid), "-o", "command="], capture_output=True, text=True).stdout
        if not ("oracle" in cmd and "serve" in cmd):                  # not another program that took its pid since
            return False
        os.kill(pid, signal.SIGTERM)
        t = time.time()
        while time.time() - t < 10:
            try:
                os.kill(pid, 0)
            except OSError:
                break
            time.sleep(0.2)
        return True
    except (OSError, ValueError):
        return False


def stop():
    """oracle serve stop: stop the one running now, to try the pages without it. Started at login, it starts again at
    the next login (the setting of --login stays); oracle serve starts it at once. The runs under way go on."""
    stopped = False
    if sys.platform == "darwin" and os.path.exists(AGENT):
        stopped = not subprocess.run(["launchctl", "bootout", f"gui/{os.getuid()}/{LABEL}"],
                                     capture_output=True).returncode
    elif sys.platform.startswith("linux") and not in_wsl() and os.path.exists(UNIT):
        stopped = not subprocess.run(["systemctl", "--user", "stop", "oracle-serve.service"],
                                     capture_output=True).returncode
    stopped = stop_by_hand() or stopped
    if not stopped:
        print("oracle serve: none is running.")
        return 1
    again = ("oracle serve start, or at the next login" if installed() else "oracle serve start")
    print(f"oracle serve: stopped. The runs under way go on. Start it again with {again}.")
    return 0


def serve(port=None):
    migrate()
    mimetypes.add_type("application/javascript", ".js")
    mimetypes.add_type("application/manifest+json", ".webmanifest")
    mimetypes.add_type("font/woff2", ".woff2")
    # the port: given (--port) it becomes the one of Oracle from now on; else the one chosen before, or 8765. Taken
    # by another program (another user on a shared server), the next free one is taken and kept, said once
    given = port is not None
    now = running_port()
    if given and now and now != port:                                # one runs on another port: one Oracle at a time
        print(f"oracle serve: already running on port {now}. Stop it first (oracle serve stop), then "
              f"oracle serve start --port {port}.")
        return 1
    port = port or chosen_port()
    if given:
        choose_port(port)
    if not free(port) and answers(port):                             # an oracle serve already: nothing to do
        print(f"oracle serve: already running, http://localhost:{port}/ (oracle open opens it).")
        return 0
    if not free(port) and not given:
        new = next((p for p in range(port + 1, port + 100) if free(p)), None)
        if new:
            print(f"oracle serve: port {port} is taken by another program. Oracle uses port {new} from now on "
                  f"(oracle serve start --port to choose another).")
            port = new
            choose_port(port)
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    except OSError:
        print(f"oracle: port {port} is taken by another program. Choose another with oracle serve start --port.")
        return 1
    httpd.site = site_dir()
    httpd.daemon_threads = True
    print(f"oracle serve: http://localhost:{port}/  (this computer only)", flush=True)
    if not httpd.site:
        print("oracle: the pages of the site are not installed with this copy; only the API answers.")
    kept = load()
    print(f"  {len(kept)} folder{'s' if len(kept) != 1 else ''} kept in {CONFIG}" + "".join(f"\n    {x['path']}" for x in kept), flush=True)
    if os.environ.pop(DETACHED, None):                               # from a terminal: it lets go, the rest in serve.log
        print(MARK, flush=True)
        os.makedirs(os.path.dirname(LOG), exist_ok=True)
        fd = os.open(LOG, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
        os.dup2(fd, 1)
        os.dup2(fd, 2)
        os.close(fd)
    try:
        os.makedirs(os.path.dirname(PID), exist_ok=True)
        with open(PID, "w") as f:
            f.write(str(os.getpid()))
        with open(PORT, "w") as f:
            f.write(str(port))
    except OSError:
        pass
    again = threading.Event()
    threading.Thread(target=watch, args=(httpd, again), daemon=True).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\noracle serve: stopped.")
    finally:
        if again.is_set():
            wait_idle()
        httpd.server_close()
        if not again.is_set():
            for f in (PID, PORT):
                try:
                    os.remove(f)
                except OSError:
                    pass
    if again.is_set():
        sys.stdout.flush()
        start_again()
    return 0
