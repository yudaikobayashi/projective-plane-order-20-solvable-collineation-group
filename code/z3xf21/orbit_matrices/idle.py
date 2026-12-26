import sys, os, ctypes
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
PRIORITY = None
try:
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
    k.SetPriorityClass.restype = ctypes.c_int
    k.GetPriorityClass.argtypes = [ctypes.c_void_p]
    k.GetPriorityClass.restype = ctypes.c_uint32
    h = k.GetCurrentProcess()
    if not k.SetPriorityClass(h, 0x40):  # IDLE_PRIORITY_CLASS
        print('warning: SetPriorityClass failed', file=sys.stderr)
    PRIORITY = k.GetPriorityClass(h)
    print('priority class = 0x%x (pid %d)' % (PRIORITY, os.getpid()), flush=True)
except Exception as e:
    try:
        os.nice(19)  # not Windows: lowest priority
        print('priority nice 19 (pid %d)' % os.getpid(), flush=True)
    except Exception:
        print('warning: idle setup failed', e, file=sys.stderr)
