"""CHQ1 guard: disk watchdog (pause while free < 15 GB, resume > 20 GB; no swap condition), clean SIGTERM, atomic
JSON writes. Imported by every CHQ1 stage."""
import os, sys, json, time, shutil, signal

HERE = os.path.dirname(os.path.abspath(__file__))
LOW, HIGH = 15e9, 20e9

def _term(signum, frame):
    print("CHQ1: SIGTERM received, exiting cleanly (stage outputs are written atomically)", flush=True)
    sys.exit(143)
signal.signal(signal.SIGTERM, _term)

def disk_ok(tag=""):
    free = shutil.disk_usage(HERE).free
    if free >= LOW:
        return free
    print(f"CHQ1 watchdog [{tag}]: free disk {free/1e9:.1f} GB < 15 GB, pausing", flush=True)
    while shutil.disk_usage(HERE).free < HIGH:
        time.sleep(30)
    print(f"CHQ1 watchdog [{tag}]: free disk back above 20 GB, resuming", flush=True)
    return shutil.disk_usage(HERE).free

def dump(obj, name):
    disk_ok(name)
    p = os.path.join(HERE, name); t = p + ".tmp"
    with open(t, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
    os.replace(t, p)

def peak_rss_gb():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1e9 if sys.platform == "darwin" else r / 1e6
