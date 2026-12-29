#!/usr/bin/env python3
"""cube20 contributor client: solves Rubik's cube cosets on this machine and reports the results.

  python3 contribute.py register NAME      get an API key (saved to ~/.config/cube20/key)
  python3 contribute.py run [options]      build the solver if needed, then work until stopped (Ctrl-C)
  python3 contribute.py status             your totals and the project's progress
  python3 contribute.py selftest           build and run a short solver check (5 to 20 minutes)

run options:
  --threads N      solver threads (default: all cores)
  --lanes N        cosets solved at the same time (default: as many as fit in memory, at most cores/8);
                   0 with --verify: verification jobs only
  --machine NAME   name for this machine (default: hostname); use different names for different machines
  --verify         also run verification jobs (needs ~10 GB extra RAM and a 7.8 GB table; only if asked to)
  --once           take one batch of work, finish it, report, and exit
Key: $CUBE20_KEY, or --key KEY, or ~/.config/cube20/key. Server: $CUBE20_SERVER, else the address published at
DIRECTORY (so the server can move without a client update), else DEFAULT_SERVER.
Only Python 3.8+ and a C++ compiler (g++ or clang++) are needed. Nothing is installed outside this folder and
~/.config/cube20.
"""
import argparse, fcntl, json, os, platform, random, re, shutil, signal, socket, subprocess, sys, time, urllib.error, urllib.request

CLIENT_VERSION = 1
DEFAULT_SERVER = "https://mac-mini-1.tailaa4638.ts.net:8443"
DIRECTORY = "https://weston.github.io/cube20-census/server.json"
SERVER = os.environ.get("CUBE20_SERVER")
HERE = os.path.dirname(os.path.abspath(__file__))
SOLVER = f"{HERE}/solver"
BUILD = f"{HERE}/build"
WORK = f"{BUILD}/work"
SPOOL = f"{BUILD}/spool"
KEYFILE = os.path.expanduser("~/.config/cube20/key")
GB = 1 << 30
TABLE_BYTES = 1362493444  # p1p3h.dat
LANE_RAM = 7 * GB      # one coset in flight: 2.4 GB bitmap + 1.4 GB table + search state (measured peak ~5.6 GB)
LOGKEEP = re.compile(r"^(Tests at |Prepass at |Leaf filter|Tail:|Completed|tailjob:)")


class ServerRefused(Exception):
    """The server rejected this key or client for good (retrying cannot help)."""


def say(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)


# ---------------------------------------------------------------------------------------------------- environment
def cores():
    return os.cpu_count() or 1


def total_ram():
    try:
        if sys.platform == "darwin":
            return int(subprocess.check_output(["sysctl", "-n", "hw.memsize"]).strip())
        for l in open("/proc/meminfo"):
            if l.startswith("MemTotal:"):
                return int(l.split()[1]) * 1024
    except Exception:
        pass
    return 0


def compiler():
    for c in (os.environ.get("CXX"), "g++", "clang++", "c++"):
        if c and shutil.which(c):
            return c
    sys.exit("No C++ compiler found. Install one first (macOS: `xcode-select --install`; Debian/Ubuntu: "
             "`sudo apt install g++`; Fedora: `sudo dnf install gcc-c++`).")


def arch_flag(cxx):
    m = platform.machine().lower()
    flag = "-mcpu=native" if (m in ("arm64", "aarch64") and "clang" in subprocess.run(
        [cxx, "--version"], capture_output=True, text=True).stdout.lower()) else "-march=native"
    probe = subprocess.run([cxx, flag, "-x", "c++", "-", "-o", os.devnull], input="int main(){}", capture_output=True, text=True)
    return [flag] if probe.returncode == 0 else []


def build(verify=False, solve=True):
    """Compile the solver (and the verification tools) into build/, and generate the solver's table once."""
    os.makedirs(BUILD, exist_ok=True)
    cxx = compiler()
    flags = ["-DHALF", "-std=c++11", "-O3", "-w", "-DLEVELCOUNTS", "-DTHREADS"] + arch_flag(cxx)
    c20 = f"{SOLVER}/c20"
    h = f"{BUILD}/hcoset3h"
    if not os.path.exists(h):
        say("building the solver ...")
        subprocess.run([cxx] + flags + ["-o", h, f"{c20}/hcoset3h.cpp", f"{c20}/phase1prune2.cpp", f"{c20}/kocsymm.cpp",
                                        f"{c20}/cubepos.cpp", "-lpthread"], check=True)
    tab = f"{BUILD}/p1p3h.dat"
    if solve and (not os.path.exists(tab) or os.path.getsize(tab) != TABLE_BYTES):
        say("generating the solver's lookup table (1.4 GB, a few minutes, once) ...")
        tmpd = f"{BUILD}/tablegen"  # generated in a scratch dir and moved into place, so a killed run leaves no half table
        shutil.rmtree(tmpd, ignore_errors=True); os.makedirs(tmpd)
        subprocess.run([h, "-K", "-t", str(cores()), "-d", "1", "F1"], cwd=tmpd, check=True,
                       stdout=open(f"{BUILD}/tablegen.log", "w"), stderr=subprocess.STDOUT)
        if not os.path.exists(f"{tmpd}/p1p3h.dat") or os.path.getsize(f"{tmpd}/p1p3h.dat") != TABLE_BYTES:
            sys.exit("table generation failed, see build/tablegen.log")
        os.replace(f"{tmpd}/p1p3h.dat", tab); shutil.rmtree(tmpd, ignore_errors=True)
    if verify:
        tp = f"{SOLVER}/tp"
        if not os.path.exists(f"{BUILD}/twophase"):
            say("building twophase ...")
            subprocess.run([cxx, "-DHALF", "-std=c++11", "-O3", "-w"] + arch_flag(cxx) +
                           ["-o", f"{BUILD}/twophase", f"{tp}/twophase.cpp", f"{tp}/phase1prune.cpp", f"{tp}/phase2prune.cpp",
                            f"{tp}/kocsymm.cpp", f"{tp}/cubepos.cpp", "-lpthread"], check=True)
        if not os.path.exists(f"{BUILD}/nxopt22"):
            say("building nxopt22 ...")
            subprocess.run([cxx, "-DPS=16", "-std=c++11", "-O3", "-DHALF", "-w", "-DTHREADS", "-DEO2", "-DEP2"] + arch_flag(cxx) +
                           ["-o", f"{BUILD}/nxopt22", f"{c20}/nxopt.cpp", f"{c20}/cubepos.cpp", "-lpthread"], check=True)
        if not os.path.exists(f"{BUILD}/nxopth22b.dat"):
            say("generating nxopt22's table (7.8 GB, can take an hour, once) ...")
            subprocess.run([f"{BUILD}/nxopt22", "-t", str(cores()), "-x", "19", "-"], cwd=BUILD, stdin=subprocess.DEVNULL,
                           stdout=open(f"{BUILD}/nxtable.log", "w"), stderr=subprocess.STDOUT)


# ---------------------------------------------------------------------------------------------------- server
def server():
    global SERVER
    if not SERVER:
        SERVER = DEFAULT_SERVER
        try:
            with urllib.request.urlopen(DIRECTORY, timeout=15) as r:
                u = json.loads(r.read()).get("api", "")
            if re.fullmatch(r"https://[A-Za-z0-9.\-]+(:[0-9]+)?/?", u):
                SERVER = u
        except Exception:
            pass
    return SERVER


def api(path, body=None, key=None, timeout=120):
    h = {"Content-Type": "application/json", "User-Agent": f"cube20-client/{CLIENT_VERSION}"}
    if key:
        h["Authorization"] = "Bearer " + key
    req = urllib.request.Request(server().rstrip("/") + path, data=None if body is None else json.dumps(body).encode(),
                                 headers=h, method="GET" if body is None else "POST")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.loads(r.read())
    except urllib.error.HTTPError as e:
        try:
            msg = json.loads(e.read()).get("error", "")
        except Exception:
            msg = ""
        if e.code in (401, 403, 426):
            raise ServerRefused(f"server says: {msg or e.code}")
        raise RuntimeError(f"HTTP {e.code} {msg}")


def load_key(arg=None):
    k = arg or os.environ.get("CUBE20_KEY")
    if not k and os.path.exists(KEYFILE):
        k = open(KEYFILE).read().strip()
    if not k:
        sys.exit("No API key. Get one with `python3 contribute.py register YOURNAME`, or set CUBE20_KEY.")
    return k


def save_key(k):
    os.makedirs(os.path.dirname(KEYFILE), exist_ok=True)
    fd = os.open(KEYFILE, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    os.write(fd, (k + "\n").encode()); os.close(fd)


def lock_build():
    """Only one `run` per folder: two would adopt and collect each other's solvers."""
    os.makedirs(BUILD, exist_ok=True)
    f = open(f"{BUILD}/run.lock", "w")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        sys.exit("The client is already running in this folder. Stop it first, or use a second clone.")
    return f


# ---------------------------------------------------------------------------------------------------- solving
class Job:
    def __init__(self, item, proc=None, pid=None):
        self.item, self.proc, self.pid, self.t0 = item, proc, pid, time.time()

    @property
    def id(self):
        return self.item["id"]

    def running(self):
        if self.proc is not None:
            return self.proc.poll() is None
        # adopted from an earlier run: the pid may belong to another program by now (after a reboot), so look at it
        r = subprocess.run(["ps", "-o", "command=", "-p", str(self.pid)], capture_output=True, text=True)
        return self.id in r.stdout

    def kill(self):
        if not self.running():
            return
        try:
            os.killpg(self.proc.pid if self.proc else self.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass


def start_coset(item, T):
    cid, seq = item["id"], item["seq"]
    if not re.fullmatch(r"[0-9]+_[0-9]+_[0-9]+", cid) or not re.fullmatch(r"[URFDLB123]+", seq):
        raise ValueError(f"bad work item {item!r}")
    out = f"{WORK}/{cid}"
    for ext in (".sing", ".log"):
        if os.path.exists(out + ext):
            os.remove(out + ext)
    cmd = [f"{BUILD}/hcoset3h", "-K", "-t", str(T), "-S", "19", "-d", "19", "-L", "20", "-f", out + ".sing", seq]
    rep = os.environ.get("CUBE20_TEST_REPLAY")  # tests only: replay a stored result instead of solving
    if rep:
        cmd = [sys.executable, "-c", "import shutil,sys,time; time.sleep(1); shutil.copy(sys.argv[1]+'.sing', sys.argv[2]); "
               "sys.stdout.write(open(sys.argv[1]+'.log').read())", f"{rep}/{cid}", out + ".sing"]
    return subprocess.Popen(cmd, cwd=BUILD, stdout=open(out + ".log", "w"), stderr=subprocess.STDOUT,
                            stdin=subprocess.DEVNULL, start_new_session=True, preexec_fn=lambda: os.nice(10))


def collect_coset(job):
    out = f"{WORK}/{job.id}"
    text = open(out + ".log", errors="replace").read() if os.path.exists(out + ".log") else ""
    rc = job.proc.returncode if job.proc is not None else 0
    m = re.search(r"^Completed in ([\d.]+)", text, re.M)
    if rc != 0 or not m or not os.path.exists(out + ".sing"):
        return "failed", {"id": job.id, "err": f"rc={rc} " + text[-1500:]}
    sing = "".join(l for l in open(out + ".sing") if l.startswith("SING"))
    keep = "".join(l + "\n" for l in text.split("\n") if LOGKEEP.match(l))
    for ext in (".sing", ".log"):
        os.remove(out + ext)
    return "done", {"id": job.id, "secs": float(m.group(1)), "sing": sing, "log": keep}


def run_verify(item, T):
    """Prove or refute 'distance 20' for each position: twophase finds any <= 19-move solution quickly; positions it
    cannot solve go to nxopt22, which searches exhaustively."""
    tag = re.sub(r"[^A-Za-z0-9]", "_", item["id"])
    base = f"{WORK}/{tag}"
    pos = [x[1] for x in item["positions"]]
    cls = [x[0] for x in item["positions"]]
    prove = [x[2] if len(x) > 2 else 1 for x in item["positions"]]  # 0: the twophase screen is enough
    with open(base + ".pos", "w") as f:
        f.write("\n".join(pos) + "\n")
    tp = subprocess.run([f"{BUILD}/twophase", "-t", str(T), "-s", "19", "-M", "400000000"], cwd=BUILD,
                        stdin=open(base + ".pos"), capture_output=True, text=True)
    if tp.returncode != 0 or len(re.findall(r"^Solution ", tp.stdout, re.M)) != len(pos):
        raise RuntimeError("twophase failed: " + (tp.stdout + tp.stderr)[-300:])
    missed = set(x.strip() for x in re.findall(r"^WARNING: missed target for (.*)$", tp.stdout, re.M))
    res, surv = [], []
    for c, p, pr in zip(cls, pos, prove):
        if p.strip() in missed and not pr:
            res.append({"cls": c, "result": "screened"})
        elif p.strip() in missed:
            surv.append((c, p))
        else:
            res.append({"cls": c, "result": "le19"})
    if surv:
        with open(base + ".surv", "w") as f:
            f.write("\n".join(p for c, p in surv) + "\n")
        nx = subprocess.run([f"{BUILD}/nxopt22", "-t", str(T), "-x", "19", "-"], cwd=BUILD, stdin=open(base + ".surv"),
                            capture_output=True, text=True)
        if nx.returncode != 0:
            raise RuntimeError("nxopt22 failed: " + (nx.stdout + nx.stderr)[-300:])
        for k, (c, p) in enumerate(surv, 1):
            if re.search(rf"^Did not solve {k} ", nx.stdout, re.M):
                res.append({"cls": c, "result": "d20"})
            elif re.search(rf"^Solved {k} ", nx.stdout, re.M):
                res.append({"cls": c, "result": "le19"})
    return {"id": item["id"], "verify": res}


# ---------------------------------------------------------------------------------------------------- main loop
def cmd_run(a):
    key = load_key(a.key)
    T = a.threads or cores()
    ram = total_ram()
    lanes = a.lanes if a.lanes is not None else max(1, min(max(1, cores() // 8), int(ram // LANE_RAM) if ram else 1))
    if lanes == 0 and not a.verify:
        sys.exit("--lanes 0 only makes sense with --verify")
    if lanes and ram and ram < LANE_RAM:
        say(f"warning: this machine has {ram / GB:.0f} GB RAM; a coset needs about {LANE_RAM / GB:.0f} GB")
    per = max(1, T // max(1, lanes))
    machine = re.sub(r"[^A-Za-z0-9_.\-]", "-", a.machine or socket.gethostname().split(".")[0])[:40]
    lock = lock_build()  # held (by staying open) until the client exits
    build(a.verify, solve=lanes > 0)
    for d in (WORK, SPOOL):
        os.makedirs(d, exist_ok=True)
    say(f"cube20 client v{CLIENT_VERSION}: server {server()}, machine '{machine}', {lanes} coset(s) at a time x {per} threads"
        + (", verification on" if a.verify else ""))
    stop = {"flag": False, "hard": False}

    def on_signal(*_):
        if stop["flag"]:
            stop["hard"] = True
        stop["flag"] = True
        say("stopping: finishing the current call; running cosets are handed back (press Ctrl-C again to quit now)")
    signal.signal(signal.SIGINT, on_signal)
    signal.signal(signal.SIGTERM, on_signal)
    state_file = f"{BUILD}/running.json"
    jobs, release = [], []
    if os.path.exists(state_file):  # previous run: keep solvers that are still running, hand back the rest
        for cid, rec in json.load(open(state_file)).items():
            j = Job(rec["item"], pid=rec["pid"])
            if j.running():
                jobs.append(j); say("resumed", cid)
            else:
                release.append(cid)
    failed, next_call, backoff, vjob, got_work = [], 0.0, 5.0, None, False
    while True:
        for j in list(jobs):
            if not j.running():
                kind, info = collect_coset(j)
                jobs.remove(j)
                if kind == "done":
                    with open(f"{SPOOL}/{j.id}.json.tmp", "w") as f:
                        json.dump(info, f)
                    os.replace(f"{SPOOL}/{j.id}.json.tmp", f"{SPOOL}/{j.id}.json")
                    mins = info["secs"] / 60
                    say(f"coset {j.id} solved in {mins:.0f} min: {info['sing'].count('SING')} distance-20 positions")
                else:
                    failed.append(info); say(f"coset {j.id} FAILED: {info['err'][-200:]}")
                next_call = 0
        spooled = sorted(f for f in os.listdir(SPOOL) if f.endswith(".json"))
        if stop["flag"]:
            release += [j.id for j in jobs]
            for j in jobs:
                j.kill()
            jobs = []
        free = 0 if (stop["flag"] or (a.once and got_work)) else max(0, lanes - len(jobs))
        if time.time() >= next_call or stop["flag"]:
            done = []
            for fn in spooled[:16]:
                try:
                    done.append(json.load(open(f"{SPOOL}/{fn}")))
                except Exception:
                    os.remove(f"{SPOOL}/{fn}")
            body = {"machine": machine, "client_version": CLIENT_VERSION, "free": free,
                    "verify_free": 1 if (a.verify and vjob is None and not stop["flag"] and not (a.once and got_work)) else 0,
                    "active": [j.id for j in jobs], "done": done, "failed": failed, "release": release}
            try:
                r = api("/v1/next", body, key)
                backoff = 5.0
            except ServerRefused as e:
                for j in jobs:  # do not leave solvers running with nobody to report their results
                    j.kill()
                if os.path.exists(state_file):
                    os.remove(state_file)
                lock.close()
                sys.exit(str(e))
            except (RuntimeError, OSError, ValueError) as e:
                say("server unreachable, will retry:", str(e)[:200])
                next_call = time.time() + backoff * (0.5 + random.random())
                backoff = min(backoff * 2, 600)
                if stop["flag"] and stop["hard"]:
                    break
                time.sleep(2)
                continue
            keep = set(r.get("retry", []))
            for d in done:
                if d["id"] not in keep:
                    os.remove(f"{SPOOL}/{d['id']}.json")
            for n in r.get("notes", []):
                say("server:", n)
            failed, release = [], []
            for cid in r.get("cancel", []):
                for j in list(jobs):
                    if j.id == cid:
                        say("coset", cid, "no longer needed, stopping it"); j.kill(); jobs.remove(j)
            got_work = got_work or bool(r.get("work"))
            for item in r.get("work", []):
                if item.get("mode") == "verify":
                    say(f"verifying {len(item['positions'])} positions ...")
                    try:
                        res = run_verify(item, T)
                        with open(f"{SPOOL}/{re.sub('[^A-Za-z0-9]', '_', item['id'])}.json", "w") as f:
                            json.dump(res, f)
                    except Exception as e:
                        failed.append({"id": item["id"], "err": repr(e)[:500]})
                    next_call = 0
                    continue
                try:
                    jobs.append(Job(item, proc=start_coset(item, per)))
                    say(f"coset {item['id']} started")
                except Exception as e:
                    failed.append({"id": item["id"], "err": "start: " + repr(e)[:500]})
            with open(state_file + ".tmp", "w") as f:
                json.dump({j.id: {"item": j.item, "pid": j.proc.pid if j.proc else j.pid} for j in jobs}, f)
            os.replace(state_file + ".tmp", state_file)
            if stop["flag"] or (a.once and not jobs and not failed and not os.listdir(SPOOL)):
                break
            if failed or release:
                next_call = time.time() + 2
            elif r.get("work") or not free:
                next_call = time.time() + float(r.get("lease", 14400)) / 4 * (0.75 + 0.5 * random.random())
            else:
                ra = float(r.get("retry_after") or 60)
                if not jobs:
                    say(f"no work available right now, checking again in {ra / 60:.0f} min")
                next_call = time.time() + ra * (0.75 + 0.5 * random.random())
        time.sleep(2)
    say("stopped.")


def cmd_register(a):
    if os.path.exists(KEYFILE) and not a.force:
        sys.exit(f"You already have a key in {KEYFILE}. Use --force to replace it.")
    r = api("/v1/register", {"name": a.name})
    save_key(r["key"])
    print(f"Registered as '{r['name']}'. Your key is saved in {KEYFILE} (keep it private).")
    print("Next: python3 contribute.py run")


def cmd_status(a):
    s = api("/v1/stats")
    c = s["cosets"]
    done = s.get("all_time", {}).get("cosets", c["done"])
    new = s.get("new_distance20", {}).get("positions", 0)
    print(f"project: {done:,} cosets solved, {c['in_progress']:,} in progress, {c['queued']:,} queued; "
          f"{new:,} new distance-20 positions found; {s['machines_active']} machines active")
    k = a.key or os.environ.get("CUBE20_KEY") or (open(KEYFILE).read().strip() if os.path.exists(KEYFILE) else None)
    if k:
        m = api("/v1/me", None, k)
        print(f"you ({m['name']}): {m['cosets_credited']} cosets credited, {m['cosets_in_progress']} in progress, "
              f"{m['cosets_awaiting_confirmation']} awaiting confirmation, {m['machines_last_2h']} machine(s) active; "
              f"status {m['status']}")


def cmd_selftest(a):
    """Short local run: build, then solve the first levels of one coset and check the per-level counts."""
    build(False)
    os.makedirs(WORK, exist_ok=True)
    say("running a short solver test (a few minutes) ...")
    r = subprocess.run([f"{BUILD}/hcoset3h", "-K", "-t", str(cores()), "-S", "15", "-d", "15", "-L", "20",
                        "-f", f"{WORK}/selftest.sing", "R1U2F3"], cwd=BUILD, capture_output=True, text=True)
    lv = {int(m.group(1)): int(m.group(2)) for m in re.finditer(r"^Tests at (\d+) \d+ in \S+ uniq (\d+)", r.stdout, re.M)}
    expect = {3: 2, 4: 22, 5: 162, 6: 1212, 7: 8668, 8: 57908, 9: 368587, 10: 2266781, 11: 13246251, 12: 73454533,
              13: 383649468, 14: 1779397018, 15: 6395556919}
    bad = [d for d in expect if lv.get(d) != expect[d]]
    if bad:
        sys.exit(f"SELFTEST FAILED at levels {bad}: got {[lv.get(d) for d in bad]}")
    say("selftest OK: the solver reproduces the reference counts.")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("--threads", type=int); r.add_argument("--lanes", type=int)
    r.add_argument("--machine"); r.add_argument("--verify", action="store_true"); r.add_argument("--once", action="store_true")
    r.add_argument("--key")
    g = sub.add_parser("register"); g.add_argument("name"); g.add_argument("--force", action="store_true")
    s = sub.add_parser("status"); s.add_argument("--key")
    sub.add_parser("selftest")
    a = p.parse_args()
    try:
        {"run": cmd_run, "register": cmd_register, "status": cmd_status, "selftest": cmd_selftest}[a.cmd](a)
    except ServerRefused as e:
        sys.exit(str(e))
    except urllib.error.URLError as e:
        hint = ""
        if "CERTIFICATE_VERIFY_FAILED" in str(e.reason):
            hint = "\nPython cannot find its TLS certificates. On macOS with Python from python.org, run " \
                   "'Install Certificates.command' in the Python folder in Applications."
        sys.exit(f"cannot reach the project server: {e.reason}{hint}")
    except RuntimeError as e:
        sys.exit(f"server error: {e}")
    except subprocess.CalledProcessError as e:
        sys.exit(f"command failed (exit {e.returncode}): {' '.join(map(str, e.cmd))[:300]}")


if __name__ == "__main__":
    main()
