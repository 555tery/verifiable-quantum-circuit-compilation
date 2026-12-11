"""INV-077: isolated source build profiling hook.
This file is mounted read-only as sitecustomize.py in the sandbox. Profile
actual Python child processes, including nested source builder invocations.
No circuit or verifier modification.
"""
import atexit
import cProfile
import os
import pathlib
import sys
import time
if os.environ.get("INV_PROFILE") == "1":
    profiler = cProfile.Profile()
    profiler.enable()
    def finish():
        profiler.disable()
        dest=pathlib.Path("/out/profiles")
        dest.mkdir(exist_ok=True)
        stem=pathlib.Path(sys.argv[0]).name.replace("/", "_")[:80]
        profiler.dump_stats(str(dest / ("%s-%d.prof" % (stem,os.getpid()))))
    atexit.register(finish)
