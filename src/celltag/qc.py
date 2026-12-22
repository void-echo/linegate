import sys
import linegate.qc as _impl

if __name__ == "__main__":
    _impl._main()
else:
    sys.modules[__name__] = _impl
