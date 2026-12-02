"""minus / nc_patch: import this BEFORE the ref3_dilute row modules to evaluate them for SU(N), N from env NC (default 3).
The row modules call Colour(3) at import time; the patch makes Colour ignore its argument."""
import os, sys
sys.path.insert(0, '/home/user/correlations/nlo_review/paper/notes/scripts/ref3_dilute')
import v0_common
NC = int(os.environ.get('NC', '3'))
_Orig = v0_common.Colour
class ColourN(_Orig):
    def __init__(self, N=3):
        super().__init__(NC)
v0_common.Colour = ColourN
