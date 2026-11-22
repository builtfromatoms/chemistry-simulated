# PySCF 2.15 on Windows can fail to load libdft.dll unless libxc is loaded first.
# Import this before pyscf.dft. Does nothing on Linux or macOS.
import ctypes
import os
import sys

if sys.platform == "win32":
    import pyscf

    libdir = os.path.join(os.path.dirname(pyscf.__file__), "lib")
    os.add_dll_directory(libdir)
    for name in ("libxc.dll", "libxc_itrf.dll", "libxcfun.dll", "libxcfun_itrf.dll", "libdft.dll"):
        path = os.path.join(libdir, name)
        if os.path.exists(path):
            ctypes.CDLL(path)
