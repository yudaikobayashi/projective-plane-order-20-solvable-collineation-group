"""Idle priority for this process (written independently for s81_verify)."""
import ctypes, os
k32 = ctypes.windll.kernel32
k32.GetCurrentProcess.restype = ctypes.c_void_p
k32.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
k32.GetPriorityClass.argtypes = [ctypes.c_void_p]
k32.GetPriorityClass.restype = ctypes.c_uint32
_h = k32.GetCurrentProcess()
k32.SetPriorityClass(_h, 0x40)
PRIO = k32.GetPriorityClass(_h)
LINE = "priority class = 0x%x (pid %d)" % (PRIO, os.getpid())
assert PRIO == 0x40, LINE
