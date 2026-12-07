"""Run the Fortran for a parameter file, follow it, and keep everything of the run in one folder.

    <system>/
        data/              the data files of the system, whole (Prepare puts them there)
        <name>/            the run: what Prepare writes, then what the run writes
            parameters.toml  the parameter file (<name>.toml in the runs made before 2026-12-07, still read)
            *.csv          the measurements it uses (a copy, with a first line saying where it comes from)
            log.txt        everything the Fortran wrote, and what oracle run says when it has no terminal
            note.txt       the note of the parameter file, to be changed at any time (by hand, or on the Follow page)
            status.json    progress, rewritten every few seconds (for the Follow page of the site)
            results.dat.gz the orbits drawn by the MCMC (for the Analyze page)
            work/          what only the Fortran reads: data.dat (the data, as it reads them), input.txt (the answers
                           given to it), dump.dat (state of the chains, to continue an interrupted run). The runs made
                           before work/ have these three files in the folder of the run: still read there.

The name of a run is that of its parameter file, X.toml -> X, or of its folder for a parameters.toml. A parameter file
in the folder of its run that holds no run yet is run there. Otherwise (a parameter file next to its data files, or a
run done already) a new folder <name>/ (<name>_2/, <name>_3/...) is made next to it, with a copy of the parameter
file, parameters.toml, and of its data files: no run is ever overwritten, and every run folder holds all
it needs, to be copied as it is to a server.

From a terminal, oracle run and oracle continue go to the background as soon as the folder of the run is known: the
terminal is free at once, and closing it does not stop the run (its own session). oracle stop stops it. In a batch job
(Slurm, OAR, PBS, LSF, SGE), or with --foreground, they stay in the foreground: the job lasts as long as the run.
"""

import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time

from . import __version__, translate

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MARKS = [   # what the Fortran writes, and what it tells about the run
    (re.compile(r"Random seed \(ORACLE_SEED\) =\s*(\d+)"), "seed"),
    (re.compile(r"Models kept \(ORACLE_NMODELS\) =\s*(\d+)"), "models_max"),   # size of the reserve (M064)
    (re.compile(r"Initial chi2 =\s*(\S+)"), "lm_start"),
    (re.compile(r"End of Levenberg-Marquardt"), "lm_end"),
    (re.compile(r"Chi2\+Fmap =\s*\S+\s+Chi2 =\s*(\S+)"), "lm_chi2"),
    (re.compile(r"Starting MCMC"), "mcmc"),
    (re.compile(r"Burn-in over after\s+(\d+)"), "burnin_end"),
    (re.compile(r"nmod =\s*(\d+)\s+long =\s*(\d+)\s+chi2 =(.*)"), "progress"),
    (re.compile(r"Inference now"), "collection"),
    (re.compile(r"^\s*modele\s+(\d+)"), "models"),
    (re.compile(r"countok =\s*(\d+)"), "countok"),
    (re.compile(r"Computation finished"), "finished"),
    # the parametrisation of each orbit in the MCMC, universal variables (P005), or forced by ORACLE_PTYP (P003)
    (re.compile(r"Orbit\s+(\d+)\s*:\s*parametrisation\b.*\(type\s+(\d+)\s*\)"), "ptyp"),
    (re.compile(r"Parametrisation types :((?:\s+\d+)+)"), "ptyps"),
]


WORK = "work"                     # data.dat, input.txt, dump.dat: what only the Fortran reads
STOP_FLAG = "stop.flag"           # made in the run folder to ask the Fortran (MCMC) to save its state and stop (M039)
SAVED = "Stopped on request, dump file written"
MCMC_PHASES = ("burn-in", "convergence", "collection", "writing results")
STOP_WAIT = 25                    # s: a scheduler (Slurm) kills with SIGKILL 30 s after its SIGTERM


def deaf():
    """In the Fortran process, before it starts: Ctrl-C (SIGINT, sent to the whole terminal group) and SIGTERM (sent by a
    scheduler to all the processes of a job, at its time limit) are ignored. oracle run receives them and asks the Fortran
    to save its state first (stop.flag)."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_IGN)


def ask_stop(p, log, status, mcmc):
    """Stop the Fortran. In the MCMC, by stop.flag: it writes dump.dat, removes the flag and stops, so a continued run
    loses nothing; killed after STOP_WAIT s if it has not. Before the MCMC (Levenberg-Marquardt: nothing to save), or
    at a second Ctrl-C, at once. Returns True if the state was saved at the stop."""
    timer = None
    if mcmc:
        open(STOP_FLAG, "w").close()
        timer = threading.Timer(STOP_WAIT, p.kill)
        timer.start()
    else:
        p.kill()
    saved = False
    try:
        for text in p.stdout:
            log.write(text)
            status.line(text)
            saved = saved or SAVED in text
    except KeyboardInterrupt:
        p.kill()
    p.wait()
    if timer:
        timer.cancel()
    if os.path.exists(STOP_FLAG):
        os.remove(STOP_FLAG)
    if not saved:
        status.write(phase="stopped", message="Stopped before its state was saved. Continue with oracle continue, "
                                              "from its last save (dump.dat) if it has one.")
    return saved


BATCH = ("SLURM_JOB_ID", "OAR_JOB_ID", "PBS_JOBID", "LSB_JOBID", "JOB_ID")   # JOB_ID: SGE
DETACHED = "ORACLE_DETACHED"
MARK = "oracle: in the background in "


def in_batch():
    """In a job of a batch queue: the run stays in the foreground, else the job would end at once and take it along."""
    return any(os.environ.get(k) for k in BATCH)


def detach(argv):
    """From a terminal: the same command again, in its own session (closing the terminal does not reach it), with no
    terminal. What it says goes on here until it knows the folder of the run (or fails before), then the terminal is
    given back. Returns the exit code for this terminal."""
    env = dict(os.environ, **{DETACHED: "1"})
    p = subprocess.Popen([sys.executable, "-m", "oracle"] + list(argv) + ["--foreground"], env=env,
                         stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         start_new_session=True)
    folder = None
    for line in p.stdout:
        if line.startswith(MARK):
            folder = line[len(MARK):].strip()
            break
        print(line, end="", flush=True)
    if folder is None:                               # stopped before the run started: a wrong parameter file...
        return p.wait()
    where = os.path.relpath(folder) if not os.path.relpath(folder).startswith("../..") else folder
    print("oracle: running in the background. The terminal is free, and closing it does not stop the run.\n"
          f"  follow it   the Follow page of oracle serve, or  tail -f {os.path.join(where, 'log.txt')}\n"
          f"  stop it     oracle stop {where}   (it saves its state, then  oracle continue {where})")
    return 0


def background_here(folder):
    """In the detached oracle run, once the folder is known: tells the terminal, which then lets go, and from now on
    writes into log.txt of the folder, after what the Fortran wrote (one log per run)."""
    if not os.environ.pop(DETACHED, None):
        return
    print(MARK + folder, flush=True)
    sys.stderr.flush()
    fd = os.open(os.path.join(folder, "log.txt"), os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    os.dup2(fd, 1)
    os.dup2(fd, 2)
    os.close(fd)


def binary(universal):
    """The Fortran program (parallel version): in ORACLE_BIN if given, else the one installed by pip with the package
    (oracle/bin), else code/bin of the clone (an editable install, `pip install -e .`, after `make compile`)."""
    name = "astrom_univ_mcmco_par" if universal else "astrom_mcmco_par"
    places = [os.environ["ORACLE_BIN"]] if os.environ.get("ORACLE_BIN") else \
        [os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin"), os.path.join(ROOT, "code", "bin")]
    for d in places:
        path = os.path.join(d, name)
        if os.access(path, os.X_OK):
            return path
    sys.exit(f"oracle: the Fortran program {name} is missing (looked in {', '.join(places)}). "
             "Reinstall with `pip install .`, or with an editable install run `make compile` in the clone.")


def git_commit(*paths):
    """The commit of the clone, with -modified if one of `paths` was changed since; None outside a clone."""
    if not os.path.exists(os.path.join(ROOT, ".git")):
        return None
    try:
        git = lambda *a: subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True, timeout=5).stdout.strip()
        commit = git("rev-parse", "--short", "HEAD")
        return commit + ("-modified" if git("status", "--porcelain", "--", *paths) else "") if commit else None
    except (OSError, subprocess.SubprocessError):
        return None


def versions(program):
    """What the run is made with, for status.json: the version of the package, the commit of its Python and of the
    Fortran program, a fingerprint of the program itself, and whether it was compiled before the last change of the
    Fortran sources (an editable install where `make compile` was forgotten). Installed with pip, the commit is the one
    written by setup.py next to the programs (oracle/bin/BUILD)."""
    build = os.path.join(os.path.dirname(program), "BUILD")
    v = dict(oracle=__version__, python=git_commit("oracle"), fortran=None, program=None, stale=False)
    if os.path.exists(build):
        v["fortran"] = open(build).read().strip()
        v["python"] = v["python"] or v["fortran"]               # same sources, built together
    else:
        v["fortran"] = git_commit("code")
        sources = [os.path.join(d, f) for d, _, fs in os.walk(os.path.join(ROOT, "code", "mcmc")) for f in fs
                   if f.endswith((".f", ".f90"))]
        try:
            v["stale"] = bool(sources) and max(map(os.path.getmtime, sources)) > os.path.getmtime(program)
        except OSError:
            pass
    try:
        with open(program, "rb") as f:
            v["program"] = hashlib.sha256(f.read()).hexdigest()[:12]
    except OSError:
        pass
    return v


def ran(folder):
    """Whether a run was started in this folder (it then holds its status or its log). An empty log.txt is not one:
    oracle serve makes it before it starts oracle run there, to catch what it says."""
    log = os.path.join(folder, "log.txt")
    return (any(os.path.exists(os.path.join(folder, f)) for f in ("status.json", WORK, "data.dat"))
            or (os.path.exists(log) and os.path.getsize(log) > 0))


def run_folder(r):
    """Where the run of the parameter file r goes: its own folder if it is the folder of a run not started yet, else a
    new folder next to it (next to the folder of the run done already), with a copy of the parameter file and of the
    data files it names (same relative paths, so that the copy reads them)."""
    if os.path.basename(r.folder) == r.name and not ran(r.folder):
        return r.folder
    base = os.path.dirname(r.folder) if os.path.basename(r.folder) == r.name else r.folder
    folder = new_folder(base, r.name)
    shutil.copy2(r.path, os.path.join(folder, translate.PARAMS))
    for name in r.data_files():
        if os.path.isabs(name):
            continue                                                # an absolute path is read where it is
        dst = os.path.join(folder, name)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copy2(os.path.join(r.folder, name), dst)
    return folder


def new_folder(base, name):
    """<base>/<name>, or <name>_2, <name>_3... so that no run is ever overwritten."""
    path, k = os.path.join(base, name), 2
    while os.path.exists(path):
        path, k = os.path.join(base, f"{name}_{k}"), k + 1
    os.makedirs(path)
    return path


def now_iso():
    """The time now, local, with its time zone: the pages may be open in another one."""
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


class Status:
    """The progress of the run, kept in status.json (written to a temporary file, then renamed)."""

    def __init__(self, folder, run, program, name=None):
        self.path = os.path.join(folder, "status.json")
        self.s = dict(name=name or os.path.basename(folder),
                      setup=run.setup() if run else None, phase="starting",
                      started=now_iso(), updated=None, elapsed_s=0, seed=None, lm_chi2=None,
                      iterations=None, chi2_chains=None, models=0, models_max=None, countok=0, message=None,
                      steps={})                                       # when each phase began, for the Follow page
        note = run.note if run else None
        if run is None and os.path.exists(self.path):         # a continued run keeps what it was, and why
            with open(self.path) as f:
                old = json.load(f)
            note = old.get("note")                                    # a run made before note.txt: its note moves there
            self.s.update({k: old[k] for k in ("setup", "started", "seed", "lm_chi2", "steps", "ptyp", "models_max")
                           if k in old})
            self.s["continued"] = old.get("continued", 0) + 1
            steps = self.s.setdefault("steps", {})
            for k in ("stopped", "failed"):                           # the end of the last session, not of this one
                steps.pop(k, None)
            steps["starting"] = self.s["started"]                    # the first start (made again by older versions)
            # where it goes on from: the step it was in, not Starting (Follow would show it back at the beginning)
            was = [k for k in ("levenberg-marquardt",) + MCMC_PHASES if k in steps or k == old.get("phase")]
            if was:
                self.s["phase"] = was[-1]
            self.s["iterations"], self.s["chi2_chains"] = old.get("iterations"), old.get("chi2_chains")
            self.s["models"], self.s["countok"] = old.get("models", 0), old.get("countok", 0)
            self.s["elapsed_before_s"] = old.get("elapsed_before_s", 0) + old.get("elapsed_s", 0)
        self.s.update(host=socket.gethostname(), pid=None,            # where it runs, and with what, for the Follow page
                      oracle_pid=os.getpid(),                         # this oracle run: oracle serve stops it (SIGTERM)
                      version=versions(program))
        # the note lives in note.txt alone, where it can be changed during the run (status.json is rewritten from memory)
        path = os.path.join(folder, "note.txt")
        if note and not os.path.exists(path):
            with open(path, "w", encoding="utf-8") as f:
                f.write(note.strip() + "\n")
        self.t0, self.last, self.lock = time.time(), 0.0, threading.Lock()
        self.write()

    def beat(self, every=30):
        """Rewrite status.json every 30 s even when the Fortran says nothing (a long burn-in): a status older than
        a few minutes then means that the run no longer runs."""
        def loop():
            while not self.stopped.wait(every):
                self.write()
        self.stopped = threading.Event()
        threading.Thread(target=loop, daemon=True).start()

    def line(self, text):
        changed = False
        for rx, what in MARKS:
            m = rx.search(text)
            if not m:
                continue
            changed = True
            if what == "seed":
                self.s["seed"] = int(m.group(1))
            elif what == "lm_start":
                self.s["phase"] = "levenberg-marquardt"
            elif what == "lm_chi2":
                self.s["lm_chi2"] = float(m.group(1))
            elif what == "mcmc":
                self.s["phase"] = "burn-in"
            elif what == "burnin_end":
                self.s["phase"] = "convergence"
            elif what == "progress":
                self.s["iterations"] = int(m.group(2))
                chi2 = [float(x) for x in m.group(3).split()]
                self.s["chi2_chains"] = [min(chi2), max(chi2)] if chi2 else None
            elif what == "collection":
                self.s["phase"] = "collection"
            elif what == "models":
                self.s["models"] = int(m.group(1))
            elif what == "models_max":
                self.s["models_max"] = int(m.group(1))
            elif what == "countok":
                self.s["countok"] = int(m.group(1))
            elif what == "finished":
                self.s["phase"] = "writing results"
            elif what == "ptyp":                                      # one line per orbit, in order
                k, t = int(m.group(1)), int(m.group(2))
                types = (self.s.get("ptyp") or [])[:k - 1]
                self.s["ptyp"] = types + [None] * (k - 1 - len(types)) + [t]
            elif what == "ptyps":
                self.s["ptyp"] = [int(x) for x in m.group(1).split()]
        if self.s["phase"] == "starting" and (self.s["countok"] or self.s["iterations"]):
            self.s["phase"] = "collection" if self.s["countok"] else "burn-in"   # a continued run: no start messages
        if self.s["phase"] not in self.s["steps"]:                    # a new phase: its time, written at once
            self.write()
        elif changed and time.time() - self.last > 2:
            self.write()

    def write(self, **kw):
        with self.lock:                                               # the heartbeat writes too
            now = now_iso()
            self.s.update(kw, elapsed_s=round(time.time() - self.t0), updated=now)
            steps = self.s.setdefault("steps", {})                    # the first time in each phase; the last stop
            if self.s["phase"] not in steps or self.s["phase"] in ("stopped", "failed", "done"):
                steps[self.s["phase"]] = now if self.s["phase"] not in steps or "phase" in kw else steps[self.s["phase"]]
            tmp = self.path + ".tmp"
            with open(tmp, "w") as f:
                json.dump(self.s, f, indent=1)
            os.replace(tmp, self.path)
            self.last = time.time()


COUNTOK = re.compile(r"^\s*countok =\s*(\d+)\s*$")


class FoldedLog:
    """log.txt, with the counter of the MCMC folded: of the lines countok = n that follow each other and go up by one,
    only the last is written (6 000 lines on a short run otherwise). Where the count starts again, the value it had
    reached stays. A line held more than 30 s is written all the same, for tail -f and the Follow page."""

    def __init__(self, f):
        self.f, self.held, self.since = f, None, 0.0

    def write(self, text):
        m = COUNTOK.match(text)
        if m and self.held and int(m.group(1)) == self.held[1] + 1:
            self.held = (text, int(m.group(1)))
        else:
            self.flush()
            if m:
                self.held, self.since = (text, int(m.group(1))), time.time()
            else:
                self.f.write(text)
        if self.held and time.time() - self.since > 30:
            self.flush()

    def flush(self):
        if self.held:
            self.f.write(self.held[0])
            self.held = None


def launch(folder, answers, universal, threads, seed, verbose, run=None):
    """Run the Fortran in `folder` with `answers` on its input; returns the exit code. From here to the end of the run,
    this process works inside the folder, by relative paths as the Fortran does: the folder (or one above it) can then be
    renamed or moved during the run, its files are still written there."""
    os.chdir(folder)
    work = WORK if os.path.isdir(WORK) else os.curdir     # a run made before work/: its files where they are
    with open(os.path.join(work, "input.txt"), "w") as f:
        f.write(answers)
    if os.path.exists(STOP_FLAG):                     # left by a run killed before it read it
        os.remove(STOP_FLAG)
    resumed = os.path.exists(os.path.join(work, "dump.dat"))   # a continued run: its burn-in is done, it can save at once
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), STACKSIZE="1000000", GFORTRAN_UNBUFFERED_ALL="1")
    if seed is not None:
        env["ORACLE_SEED"] = str(seed)
    # the number of models kept after convergence (M064), from [fit] models
    if run is not None and getattr(run, "models", None):
        env["ORACLE_NMODELS"] = str(run.models)
    # the prior of the unbound orbits (M068), from [priors.unbound], unless the variables are already set
    if universal and run is not None and getattr(run, "unbound", None):
        env.setdefault("ORACLE_FLYBY_EPS", repr(run.unbound["rate"]))
        env.setdefault("ORACLE_FLYBY_SIGMA", repr(run.unbound["dispersion"]))
    # the former parametrisation asked in the parameter file: type 0 for every orbit, unless ORACLE_PTYP is already set
    if universal and run is not None and getattr(run, "parametrisation", "automatic") == "former" and not env.get("ORACLE_PTYP"):
        env["ORACLE_PTYP"] = " ".join(["0"] * len(run.orbits))
    # the parametrisation given by name for each orbit (P009), unless ORACLE_PTYP is already set
    if universal and run is not None and getattr(run, "ptyp", None) and not env.get("ORACLE_PTYP"):
        env["ORACLE_PTYP"] = " ".join(map(str, run.ptyp))
    program = binary(universal)
    status = Status(os.curdir, run, program, name=os.path.basename(folder))
    if status.s["version"]["stale"]:
        print(f"oracle: warning, {program} is older than the Fortran sources in code/. Run `make compile` in the "
              "clone to run the current code.", file=sys.stderr)
    phase = None
    # a scheduler (or kill) stops a job with SIGTERM: treat it as Ctrl-C, so the run is left ready to continue
    def stop(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, stop)
    # line by line: the log is read while the run goes (Follow, tail -f), not once 8 kB have piled up
    with open(os.path.join(work, "input.txt")) as stdin, open("log.txt", "a", buffering=1) as logfile:
        log = FoldedLog(logfile)
        p = subprocess.Popen([program], stdin=stdin, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             cwd=os.curdir, env=env, text=True, errors="replace", bufsize=1,
                             preexec_fn=deaf if os.name == "posix" else None)
        status.s["pid"] = p.pid
        status.beat()
        saved = False
        try:
            for text in p.stdout:
                log.write(text)
                status.line(text)
                saved = saved or SAVED in text                # stop.flag made by hand, out of oracle run
                if verbose:
                    print(text, end="")
                elif status.s["phase"] != phase and sys.stdout.isatty():   # in log.txt, status.json says it
                    phase = status.s["phase"]
                    print(f"  {time.strftime('%H:%M:%S')}  {phase}", flush=True)
            log.flush()
            code = p.wait()
            status.stopped.set()
        except KeyboardInterrupt:
            log.flush()
            status.stopped.set()
            print("\noracle: stopping, the Fortran saves its state (dump.dat)...", flush=True)
            saved = ask_stop(p, log, status, resumed or status.s["phase"] in MCMC_PHASES)
            log.flush()
            if not saved:
                print(f"oracle: stopped. Continue it with  oracle continue {os.getcwd()}")   # its path now
                return 130
        if saved:
            message = "Stopped, its state saved at the stop (dump.dat). Continue with oracle continue."
            status.write(phase="stopped", message=message)
            print(f"oracle: stopped and saved. Continue it with  oracle continue {os.getcwd()}")  # its path now
            return 130
    return code, status


def finish(folder, code, status):
    """After launch, inside the folder of the run (its path may have changed since: os.getcwd() gives the new one)."""
    folder = os.getcwd()
    results = "results.dat"
    if os.path.exists(results):                      # compressed: Analyze reads .gz, and it is 8 times smaller
        with open(results, "rb") as src, gzip.open(results + ".gz", "wb", compresslevel=6) as dst:
            shutil.copyfileobj(src, dst)
        os.remove(results)
    log = open("log.txt", errors="replace").read()
    stop = re.findall(r"^\s*(Error.*|.*not found.*)$", log, flags=re.M)
    if code == 0 and not stop:
        status.write(phase="done")
        what = "Results" if os.path.exists(results + ".gz") else "Levenberg-Marquardt solution in log.txt"
        print(f"oracle: done. {what}, in {folder}")
        return 0
    message = stop[-1].strip() if stop else f"The Fortran stopped with code {code}, see log.txt."
    status.write(phase="failed", message=message)
    print(f"oracle: failed. {message}\n        Everything is in {folder}")
    return 1


def run(toml_path, verbose=False, dry_run=False):
    try:
        r = translate.Run(toml_path)
    except translate.ConfigError as e:
        print(f"oracle: {os.path.basename(toml_path)} cannot be run:")
        for p in e.problems:
            print(f"  - {p}")
        return 2
    folder = run_folder(r)
    if os.path.isfile(os.path.join(folder, translate.PARAMS)):
        r.path = os.path.join(folder, translate.PARAMS)                 # the copy of the run: setup.file of status.json
    os.makedirs(os.path.join(folder, WORK), exist_ok=True)
    with open(os.path.join(folder, WORK, "data.dat"), "w") as f:
        f.write(r.data_file())
    # the names as the Fortran opens them, from the folder of the run: kept in dump.dat, read again by a continued run
    answers = r.answers(data_name=f"{WORK}/data.dat", dump=f"{WORK}/dump.dat")
    print(f"oracle: {r.method}, {len(r.orbits)} orbit{'s' if len(r.orbits) > 1 else ''}, "
          f"{sum(len(v) for v in r.rows.values())} measurements, {r.threads} threads -> {folder}")
    if dry_run:
        with open(os.path.join(folder, WORK, "input.txt"), "w") as f:
            f.write(answers)
        print("oracle: dry run, the Fortran was not started.")
        return 0
    background_here(folder)
    out = launch(folder, answers, r.universal, r.threads, r.seed, verbose, r)
    if isinstance(out, int):
        return out
    return finish(folder, *out)


def run_dir(target):
    """The folder of a run, from the folder itself or its parameter file."""
    folder = target
    if os.path.isfile(target):
        r = translate.Run(target)
        here = os.path.basename(r.folder) == r.name and ran(r.folder)   # the parameter file in the folder of its run
        folder = r.folder if here else os.path.join(r.folder, r.name)
    return os.path.abspath(folder)


def stop(target, wait=60):
    """Ask a run under way to save its state and stop (M039), from any terminal, on the computer of the run or one
    sharing its disk: makes stop.flag in its folder, which the Fortran reads, then waits for it to be done."""
    folder = run_dir(target)
    path = os.path.join(folder, "status.json")
    if not os.path.isfile(path):
        print(f"oracle: no run in {folder} (no status.json).")
        return 2
    st = json.load(open(path))
    if st.get("phase") in ("stopped", "done", "failed"):
        print(f"oracle: the run in {folder} is not under way ({st['phase']}), nothing to stop.")
        return 2
    open(os.path.join(folder, STOP_FLAG), "w").close()
    if st.get("phase") in ("starting", "levenberg-marquardt"):
        print("oracle: asked. It is still in the Levenberg-Marquardt, with nothing to save yet: it will save and stop "
              "as soon as its burn-in is over.")
        return 0
    print("oracle: asked, waiting for the run to save its state...", flush=True)
    t = time.time()
    while time.time() - t < wait:
        time.sleep(1)
        try:
            st = json.load(open(path))
        except (OSError, ValueError):                  # being rewritten
            continue
        if st.get("phase") == "stopped" or not os.path.exists(os.path.join(folder, STOP_FLAG)):
            print(f"oracle: stopped and saved. Continue it with  oracle continue {folder}")
            return 0
    print(f"oracle: no answer after {wait} s. The run may not be under way any more (its computer slept, or the job "
          f"was stopped), or it runs on a computer that does not see this disk. stop.flag stays in {folder}: the run "
          "reads it if it goes on.")
    return 1


def resume(target, verbose=False, threads=None):
    """Continue an interrupted run from its dump file. `target` is the run folder or its parameter file."""
    folder = run_dir(target)
    name = next((n for n in (f"{WORK}/dump.dat", "dump.dat") if os.path.isfile(os.path.join(folder, n))), None)
    if not name:                                     # dump.dat: in the folder itself for a run made before work/
        print(f"oracle: no {WORK}/dump.dat in {folder}, nothing to continue.")
        return 2
    fit = {}
    tomls = sorted(f for f in os.listdir(folder) if f.endswith(".toml"))
    tomls.sort(key=lambda f: f != translate.PARAMS)  # parameters.toml first, else <run>.toml of an older run
    if tomls:                                        # the copy of the parameter file: only [fit] is needed here
        with open(os.path.join(folder, tomls[0]), "rb") as fh:
            fit = translate.tomllib.load(fh).get("fit", {})
    universal = fit.get("variables") == "universal"
    n = threads or fit.get("threads", 8)
    every = fit.get("dump_every", 10_000_000)
    print(f"oracle: continuing {folder}")
    background_here(folder)
    out = launch(folder, f"1\n{name}\n{every}\n", universal, n, None, verbose)
    if isinstance(out, int):
        return out
    return finish(folder, *out)
