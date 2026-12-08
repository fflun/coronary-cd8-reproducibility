"""Windows compatibility: preserve Library xattrs in NTFS named data streams.
The official helper is executed unchanged. Only missing os xattr interfaces
are supplied; values are read back from the same path, including after rename.
"""
import os
import runpy
from pathlib import Path
def stream(path, name):
    name = os.fsdecode(name)
    if name not in ("user.library-file-id", "user.library-file-version"):
        raise ValueError("Unexpected Library metadata attribute")
    return str(Path(os.fsdecode(path))) + ":" + name
def setxattr(path, name, value, flags=0, *, follow_symlinks=True):
    if flags:
        raise ValueError("Unsupported flags")
    with open(stream(path, name), "wb") as f:
        f.write(value)
def getxattr(path, name, *, follow_symlinks=True):
    with open(stream(path, name), "rb") as f:
        return f.read()
if os.name != "nt" or hasattr(os, "setxattr"):
    raise RuntimeError("This adapter is only for missing Windows xattr API")
os.setxattr = setxattr
os.getxattr = getxattr
runpy.run_path(str(Path(__file__).with_name("library_file_transfer.py")), run_name="__main__")
