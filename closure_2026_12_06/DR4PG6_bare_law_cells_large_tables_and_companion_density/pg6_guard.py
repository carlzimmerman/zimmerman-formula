#!/usr/bin/env python3
"""DR4PG6 machine guard (criteria section 6): 10 processes at >= 40 % memory free, 4 at 30-40 %, wait below 30 %; swap not
rising by more than 256 MB between checks; free disk >= 158 GB decimal (D2; was 156); from D2, 10 processes only at >= 60 % free, else 4.  Installed into pg4_run's pool dispatch.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import subprocess, os, time


def machine():
    mp_ = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    free = float(mp_.split(":")[-1].strip().rstrip("%"))
    sw = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    used = float(sw.split("used =")[1].split("M")[0])
    st = os.statvfs(os.path.dirname(os.path.abspath(__file__)))
    return free, used, st.f_bavail * st.f_frsize / 1e9


def nproc_now():
    free, _, _ = machine()
    return 10 if free >= 60 else 4                    # D2: at most 4 while the local model is loaded


def guard_factory(nproc):
    need = 40 if nproc > 4 else 30

    def guarded(jobs):
        last = None
        for j in jobs:
            while True:
                free, used, disk = machine()
                rising = last is not None and used > last + 256
                last = used
                if free >= need and disk >= 158 and not rising:
                    break
                print(f"  [guard] memory free {free:.0f} % (need {need}), swap {used:.0f} MB{' rising' if rising else ''}, "
                      f"disk {disk:.1f} GB: waiting", flush=True)
                time.sleep(90)
            yield j
    return guarded


def install(RUN):
    """choose the process count now and install the matching guard into pg4_run; returns the count."""
    while True:
        free, _, disk = machine()
        if free >= 30 and disk >= 158:
            break
        print(f"  [guard] memory free {free:.0f} %, disk {disk:.1f} GB: waiting to start", flush=True)
        time.sleep(90)
    n = nproc_now()
    RUN.guarded = guard_factory(n)
    return n
