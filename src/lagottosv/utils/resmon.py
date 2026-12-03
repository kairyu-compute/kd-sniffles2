#!/usr/bin/env python3
#
# LagottoSV (derived from Sniffles2 v2.8.1)
# Original Sniffles2 header:
# Created:     14.01.2024
# Author:      Hermann Romanek
# Maintainer:  Hermann Romanek
# Contact:     sniffles@romanek.at
#
"""Resource monitoring utilities (memory tracking and worker recycle hints) for LagottoSV."""
import logging
import os
import time
from dataclasses import dataclass
from datetime import datetime
from threading import Event, Thread

from lagottosv.config import SnifflesConfig


log = logging.getLogger('lagottosv.ResourceMonitor')


@dataclass
class MemoryUsage:
    """
    A snapshot of memory usage for this process and all its workers
    """
    pid: int
    mem: float  # RSS in KiB


class ResourceMonitor:
    _pid: int
    _parent: float
    _unknown: float
    _workers: dict[int, MemoryUsage]
    _filename = None

    WORKER_MEMORY_LIMIT = 1024 * 1024 * 2  # in KiB

    def __init__(self, config: SnifflesConfig, start_thread: bool = True, worker_memory_limit_kib: int | None = None):

        self._slots = config.threads
        self._update_interval = config.dev_monitor_memory or 30.0
        self._pid = os.getpid()
        self._update_thread = None
        self._stop_event = Event()
        self._last_update_monotonic = 0.0
        self._parent = 0.0
        if worker_memory_limit_kib is not None and worker_memory_limit_kib > 0:
            self.WORKER_MEMORY_LIMIT = int(worker_memory_limit_kib)

        try:
            from psutil import Process
        except ImportError:
            logging.getLogger('lagottosv.dependencies').warning(
                'Dependency psutil not available - resource monitoring is disabled.'
            )
            self._process = None
            self._workers = {}
            self._running = False
            self._file = None
        else:
            self._process = Process(self._pid)

            self._running = True

            if config.dev_monitor_memory:
                file_prefix = config.dev_monitor_filename if config.dev_monitor_filename is not None else "memory"
                self._filename = filename = f'{file_prefix}-{config.run_id}.csv'
                try:
                    self._file = open(filename, "w")
                    self._file.write(self._generate_header())
                except Exception:
                    log.exception(f'Unable to write memory usage to {filename}')
                    self._file = None
                else:
                    log.info(f'Logging memory usage to {filename}')
            else:
                self._file = None

            self.update()
            if start_thread:
                self.start()

    def start(self) -> None:
        if self._process is not None and self._update_thread is None and self._running:
            self._stop_event.clear()
            self._update_thread = Thread(target=self._run_update, daemon=True)
            self._update_thread.start()

    def pause_for_fork(self) -> bool:
        """Stop and join any background thread before os.fork() on Darwin.

        Returns True if a background thread was running and should be resumed after fork.
        """
        if self._update_thread is None:
            return False
        self._stop_event.set()
        self._update_thread.join(timeout=5.0)
        self._update_thread = None
        return True

    def resume_after_fork(self) -> None:
        """Restart the background thread after os.fork() completes."""
        if self._running and self._process is not None and self._update_thread is None:
            self.start()

    def poll_if_due(self, now: float | None = None) -> None:
        """Synchronously refresh RSS snapshots on the main thread when due.

        Used by the event-driven worker loop so macOS parent processes stay strictly
        single-threaded across both initial worker fork() and maybe_recycle() forks.
        """
        if not self._running or self._process is None:
            return
        cur = time.monotonic() if now is None else now
        if cur - self._last_update_monotonic >= self._update_interval:
            self.update()

    @property
    def parent(self) -> float:
        return self._parent

    @property
    def workers(self) -> dict[int, float]:
        """
        dict pid -> memory
        """
        return {
            obj.pid: obj.mem for obj in self._workers.values() if obj is not None
        }

    @property
    def total(self) -> float:
        return self.parent + sum(self.workers.values())

    def stop(self):
        """Stop memory monitoring thread and close any CSV log file."""
        self._running = False
        self._stop_event.set()
        if self._update_thread is not None:
            self._update_thread.join(timeout=2.0)
            self._update_thread = None
        if self._file is not None:
            try:
                self._file.close()
            except Exception:
                pass
            self._file = None

    def _generate_header(self):
        return f'''total,pidp,memp,{','.join(f'pid{i},mem{i}' for i in range(self._slots))}\n'''

    def update(self):
        if self._process is None:
            return
        self._parent = self._process.memory_info().rss / 1024.0
        workers = {}
        for child in self._process.children():
            try:
                workers[child.pid] = MemoryUsage(child.pid, child.memory_info().rss / 1024.0)
            except Exception:
                continue
        self._workers = workers
        self._last_update_monotonic = time.monotonic()

        if self._file is not None and not self._file.closed:
            current_datetime = datetime.now()
            self._file.write(f'''{current_datetime}|{','.join(self.generate())}\n''')
            self._file.flush()

    def _run_update(self):
        while self._running and not self._stop_event.is_set():
            self.update()
            self._stop_event.wait(self._update_interval)

    def generate(self):
        yield str(self.total)
        yield str(self._pid)
        yield str(self.parent)
        for k, v in self.workers.items():
            yield str(k)
            yield str(v)

    @property
    def filename(self) -> str:
        return self._filename

    def __call__(self, worker_id: int, worker_pid: int) -> bool:
        """
        Call the resource monitor to get a recycle hint. Returns True if the given process should recycle.
        """
        if worker_pid in self._workers:
            return self._workers[worker_pid].mem > self.WORKER_MEMORY_LIMIT

        return False
