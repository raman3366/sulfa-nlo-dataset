"""Interpreter and numerical-library facts of the running venv (printed as JSON)."""
import contextlib
import io
import json
import platform
import sys
import sysconfig

import numpy as np
import scipy
import spglib
import gemmi
import ase

info = dict(version=sys.version, executable=sys.executable, base_prefix=sys.base_prefix, machine=platform.machine(),
            libc=platform.libc_ver(), float_info=str(sys.float_info), hash_info=str(sys.hash_info),
            cc=sysconfig.get_config_var("CC"), cflags=sysconfig.get_config_var("CFLAGS"),
            numpy=np.__version__, scipy=scipy.__version__, spglib=spglib.__version__, gemmi=gemmi.__version__,
            ase=ase.__version__)
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    np.show_runtime()
info["numpy_runtime"] = buf.getvalue()
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    np.show_config()
info["numpy_config_blas"] = [l for l in buf.getvalue().splitlines() if "openblas" in l.lower() or "version" in l.lower()][:12]
print(json.dumps(info, indent=1))
