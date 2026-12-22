"""Runs lovebomb in worker processes, with a time limit, on behalf of the Flask app.

    pool = Pool(size=2)
    blocks = pool.run({"job": "workspace", "text": "y'' + y = 0"}, timeout=20)

A worker that runs past the limit is killed and replaced; whatever it had finished is kept.
"""
from __future__ import annotations

import atexit
import json
import os
import queue
import subprocess
import sys
import threading
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STARTUP = 120            # seconds a worker may take to load
KEEP = ("PATH", "HOME", "LANG", "LC_ALL", "TMPDIR", "TEMP", "TMP", "SYSTEMROOT", "USERPROFILE", "MPLCONFIGDIR",
        "XDG_CACHE_HOME", "XDG_CONFIG_HOME", "TORCH_HOME", "PYTHONPATH", "OMP_NUM_THREADS")
SLOW = ("This took longer than {:g} seconds, so it was stopped. "
        "A narrower range or a simpler expression usually helps.")
DIED = "The calculation stopped unexpectedly, probably because it needed too much memory. Try a smaller problem."


class Busy(Exception):
    """Every worker is occupied."""


class Unavailable(Exception):
    """This kind of worker can't start here (e.g. the picture reader isn't installed)."""


class Worker:
    def __init__(self, flags=(), cpu_limit=0):
        # Only what Python needs: the server's own settings and secrets stay out of the worker.
        env = {k: os.environ[k] for k in KEEP if k in os.environ}
        env.update(MPLBACKEND="Agg", PYTHONIOENCODING="utf-8", LOVEBOMB_CPU_LIMIT=str(cpu_limit))
        # Works from a checkout (../lovebomb) as well as with lovebomb installed.
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(HERE.parent), env.get("PYTHONPATH", "")]))
        self.proc = subprocess.Popen([sys.executable, str(HERE / "worker.py"), *flags], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, text=True, encoding="utf-8", env=env)
        self.lines = queue.Queue()
        threading.Thread(target=self._listen, daemon=True).start()
        self.ready = False

    def _listen(self):
        for line in self.proc.stdout:
            self.lines.put(line)
        self.lines.put(None)                           # the process ended

    def wait_ready(self):
        if self.ready:
            return
        try:
            line = self.lines.get(timeout=STARTUP)
        except queue.Empty:
            line = None
        msg = json.loads(line) if line else {"ready": False, "why": "the calculation process didn't start"}
        if not msg.get("ready"):
            self.kill()
            raise Unavailable(msg.get("why", ""))
        self.ready = True

    def run(self, job, timeout):
        """(blocks, problem). problem is None, or says why there is no more; then this worker is finished with."""
        self.wait_ready()
        out, end = [], time.monotonic() + timeout
        try:
            self.proc.stdin.write(json.dumps(job) + "\n")
            self.proc.stdin.flush()
        except OSError:
            return out, DIED
        while True:
            try:
                line = self.lines.get(timeout=max(0.0, end - time.monotonic()))
            except queue.Empty:
                return out, SLOW.format(timeout)
            if line is None:
                return out, DIED
            msg = json.loads(line)
            if msg.get("done"):
                return out, None
            out.append(msg["block"])

    def kill(self):
        self.proc.kill()
        self.proc.wait()


class Pool:
    def __init__(self, size=2, flags=(), limit=20):
        self.flags, self.limit = flags, limit
        self.idle = queue.LifoQueue()
        self.all = set()
        self.lock = threading.Lock()
        for _ in range(size):
            self._add()
        atexit.register(self.close)

    def _add(self):
        w = Worker(self.flags, cpu_limit=self.limit + 10)
        with self.lock:
            self.all.add(w)
        self.idle.put(w)

    def run(self, job, timeout=None):
        """The answer as a list of blocks. Raises Busy if no worker frees up in time."""
        timeout = timeout or self.limit
        try:
            w = self.idle.get(timeout=timeout)
        except queue.Empty:
            raise Busy from None
        problem = DIED
        try:
            blocks, problem = w.run(job, timeout)
        finally:
            if problem is None:
                self.idle.put(w)
            else:
                w.kill()
                with self.lock:
                    self.all.discard(w)
                self._add()
        if problem:
            blocks.append({"type": "error", "text": problem})
        return blocks

    def close(self):
        with self.lock:
            for w in self.all:
                w.proc.kill()
            self.all.clear()
