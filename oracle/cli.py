"""Command line: oracle run, stop, continue (a run), oracle open (the pages; open <server> and close <server>, those of a
server), oracle serve start|stop|status
(the server of the pages). The list of all of them is in the documentation of the site (Commands)."""
import argparse
import os
import sys

from . import __version__, runner


def main(argv=None):
    ap = argparse.ArgumentParser(prog="oracle", description="Oracle, orbit fitting of stellar and planetary companions by MCMC.")
    ap.add_argument("--version", action="version", version=f"oracle {__version__}")
    sub = ap.add_subparsers(dest="command", required=True, metavar="{run,continue,stop,open,update,serve}")
    r = sub.add_parser("run", help="run a parameter file written by the Prepare page")
    r.add_argument("target", metavar="<file.toml>", help="the parameter file")
    r.add_argument("--verbose", action="store_true", help="show everything the Fortran writes")
    r.add_argument("--dry-run", action="store_true", help="check and write the run folder, without starting the Fortran")
    r.add_argument("--foreground", action="store_true", help="keep the terminal until the run ends (in a batch job, "
                   "always)")
    c = sub.add_parser("continue", help="continue a stopped run from its saved state")
    c.add_argument("target", metavar="<run>", help="the run folder (or its parameter file)")
    c.add_argument("--threads", type=int, metavar="<n>", help="a number of threads other than the one of the run")
    c.add_argument("--verbose", action="store_true", help="show everything the Fortran writes")
    c.add_argument("--foreground", action="store_true", help="keep the terminal until the run ends (in a batch job, "
                   "always)")
    t = sub.add_parser("stop", help="save the state of a run under way and stop it; continue later with oracle continue")
    t.add_argument("target", metavar="<run>", help="the run folder (or its parameter file)")
    # oracle open <server> and oracle close <server>: not tried on a real server yet, kept out of the help and the
    # documentation until then (recherche/notes/site_a_faire.md, Pages of a server)
    o = sub.add_parser("open", help="open Oracle in the default browser (starts oracle serve if needed)")
    o.add_argument("server", nargs="?", help=argparse.SUPPRESS)
    sub.add_parser("close").add_argument("server", metavar="<server>")
    sub.add_parser("update", help="install the last version of Oracle (refused while a run goes on)")
    v = sub.add_parser("serve", help="the server of the pages on this computer")
    vs = v.add_subparsers(dest="action", required=True)
    st = vs.add_parser("start", help="start it now, in the background")
    st.add_argument("--port", type=int, metavar="<port>", help="the port on this computer, kept from then on (default 8765)")
    st.add_argument("--foreground", action="store_true", help="keep the terminal until it is stopped (Ctrl-C)")
    st.add_argument("--login", action="store_true", help="also at each login, by the system (for good)")
    vs.add_parser("stop", help="stop it now (the runs under way go on)").add_argument(
        "--login", action="store_true", help="and no longer at login")
    vs.add_parser("status", help="yours (running or not, at login or not, its port), and those of other users")
    vs.add_parser("port", help=argparse.SUPPRESS)                   # for oracle open <server>, through ssh
    argv = sys.argv[1:] if argv is None else argv
    a = ap.parse_args(argv)
    if a.command == "serve":
        from . import serve
        if a.action == "status":
            return serve.listing_servers()
        if a.action == "port":
            return serve.port_here()
        if a.action == "stop":
            return serve.uninstall() if a.login else serve.stop()
        if a.login:
            if a.port and a.port != serve.chosen_port():
                serve.choose_port(a.port)
            return serve.install()
        if os.name == "posix" and not a.foreground and sys.stdin.isatty() and not os.environ.get(serve.DETACHED):
            return serve.detach(argv)
        return serve.serve(a.port)
    if a.command == "update":
        from . import update
        return update.update()
    if a.command == "open" and a.server:
        from . import remote
        return remote.open_remote(a.server)
    if a.command == "close":
        from . import remote
        return remote.close_remote(a.server)
    if a.command == "open":
        from . import serve
        return serve.open_app()
    if a.command == "stop":
        return runner.stop(a.target)
    # from a terminal: to the background as soon as the folder of the run is known (not in a batch job)
    if (os.name == "posix" and not a.foreground and not getattr(a, "dry_run", False) and not runner.in_batch()
            and sys.stdin.isatty() and not os.environ.get(runner.DETACHED)):
        from . import serve
        serve.offer()                        # asked here, in the terminal, before it is given back
        return runner.detach(argv)
    if not getattr(a, "dry_run", False):  # once, in a terminal: offer oracle serve at each login
        from . import serve
        serve.offer()
    if a.command == "continue":
        return runner.resume(a.target, a.verbose, a.threads)
    return runner.run(a.target, a.verbose, a.dry_run)


if __name__ == "__main__":
    sys.exit(main())
