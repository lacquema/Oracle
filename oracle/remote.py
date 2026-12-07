"""oracle open <server>, oracle close <server>: Oracle of a computing server in the browser of this computer.

    oracle open <server>     start oracle serve on the server if it does not run (by ssh), open an SSH tunnel from a
                             free port of this computer to its port, and open the pages there
    oracle close <server>    close that tunnel (oracle serve goes on on the server, and the runs too)

<server> is what ssh takes: a name of ~/.ssh/config, or user@host. Two ssh connections: one asks the server for its
port, the other holds the tunnel, in the background (ssh -f), until oracle close or the end of the session of this
computer. With a key or a ControlMaster in ~/.ssh/config, no password is asked.

The tunnel listens on this computer only (127.0.0.1), from 8766 up: 8765 is for the oracle serve of this computer, so
that both can be open, each in its own tab. The tunnels are kept in ~/.oracle/tunnels.json (server, port of this
computer, port of the server), to open the same one again.
"""
import json
import os
import re
import subprocess
import time
import webbrowser

from . import serve

TUNNELS = os.path.join(serve.HOME, "tunnels.json")
# on the server: its oracle, on the PATH or where the documentation installs it, asked for its port
REMOTE = ('for o in oracle "$HOME/oracle-env/bin/oracle" "$HOME/.local/bin/oracle"; do '
          'if command -v "$o" >/dev/null 2>&1; then exec "$o" serve port; fi; done; echo ORACLE-NONE')
# a name for ssh, never an option of it (-oProxyCommand=... would run a command)
NAME = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9._@-]*$")


def load():
    try:
        with open(TUNNELS) as f:
            d = json.load(f)
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def save(d):
    os.makedirs(serve.HOME, exist_ok=True)
    with open(TUNNELS + ".tmp", "w") as f:
        json.dump(d, f, indent=1)
    os.replace(TUNNELS + ".tmp", TUNNELS)


def listening(port):
    """The programs that listen on this port of this computer: [(pid, command)] (lsof), [] if none or no lsof."""
    try:
        out = subprocess.run(["lsof", "-nP", f"-iTCP:{port}", "-sTCP:LISTEN", "-Fpc"], capture_output=True,
                             text=True, timeout=5).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    rows, pid = [], None
    for line in out.splitlines():
        if line.startswith("p"):
            pid = int(line[1:])
        elif line.startswith("c") and pid:
            rows.append((pid, line[1:]))
    return rows


def ours(server, rec):
    """Whether the tunnel kept for this server still answers: an oracle serve of another computer on its port."""
    d = serve.hello(rec.get("port", 0), timeout=2)
    return bool(d) and d.get("host") != serve.socket.gethostname()


def free_port(start=8766):
    taken = {serve.chosen_port()} | {r.get("port") for r in load().values()}
    port = start
    while port in taken or not serve.free(port):
        port += 1
    return port


def open_remote(server):
    if not NAME.match(server):
        print(f"oracle: {server} is not a name of a server for ssh (a name of ~/.ssh/config, or user@host).")
        return 2
    tunnels = load()
    rec = tunnels.get(server)
    if rec and ours(server, rec):
        url = f"http://localhost:{rec['port']}/"
        webbrowser.open(url)
        print(f"oracle: {server}, through the tunnel already open, at {url}")
        return 0
    print(f"oracle: asking {server} for its oracle serve...", flush=True)
    try:
        done = subprocess.run(["ssh", server, REMOTE], stdout=subprocess.PIPE, text=True, timeout=120)
    except subprocess.TimeoutExpired:
        print(f"oracle: {server} did not answer within 2 minutes.")
        return 1
    out = done.stdout or ""
    if "ORACLE-NONE" in out:
        print(f"oracle: no oracle on {server}. Install it there (documentation, Install, On a computing server).")
        return 1
    m = re.search(r"ORACLE-PORT (\d+)", out)
    if not m:
        why = re.search(r"ORACLE-FAILED (.*)", out)
        print(f"oracle: oracle serve did not start on {server}" + (f" ({why.group(1)})." if why else
              f" (ssh ended with code {done.returncode})."))
        return 1
    remote = int(m.group(1))
    port = free_port()
    t = subprocess.run(["ssh", "-f", "-N", "-o", "ExitOnForwardFailure=yes", "-o", "ServerAliveInterval=60",
                        "-L", f"127.0.0.1:{port}:localhost:{remote}", server])
    if t.returncode:
        print(f"oracle: the tunnel to {server} could not be opened (ssh ended with code {t.returncode}).")
        return 1
    start = time.time()
    while not serve.hello(port, timeout=1) and time.time() - start < 15:
        time.sleep(0.3)
    if not serve.hello(port, timeout=2):
        print(f"oracle: the tunnel is open on port {port}, but oracle serve of {server} does not answer through it.")
        return 1
    tunnels[server] = dict(port=port, remote=remote)
    save(tunnels)
    url = f"http://localhost:{port}/"
    webbrowser.open(url)
    print(f"oracle: {server} at {url} (port {remote} there). Close the tunnel with oracle close {server}; "
          f"oracle serve goes on there until oracle serve stop on {server}.")
    return 0


def close_remote(server):
    tunnels = load()
    rec = tunnels.pop(server, None)
    if not rec:
        print(f"oracle: no tunnel to {server} was opened by oracle open.")
        return 1
    killed = 0
    for pid, cmd in listening(rec["port"]):
        if cmd == "ssh":                                             # only the tunnel, never another program
            try:
                os.kill(pid, 15)
                killed += 1
            except OSError:
                pass
    save(tunnels)
    print(f"oracle: the tunnel to {server} on port {rec['port']} is closed." if killed else
          f"oracle: no tunnel to {server} was open any more on port {rec['port']}.")
    return 0
