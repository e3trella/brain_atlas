# Run CBIIT/ldsc ldsc.py with one Python 3 fix applied in memory (the installed code is not changed).
# ldscore/parse.py annot() uses `fh` before assignment: in Python 2 the list comprehension above it leaked its loop
# variable, so `fh` was fh_list[-1]; in Python 3 this raises UnboundLocalError whenever --overlap-annot is used.
# Usage: <ldsc python> ldsc_py3.py <ldsc_dir> <ldsc.py arguments>
import inspect
import runpy
import sys

ldsc_dir = sys.argv[1]
sys.argv = [f"{ldsc_dir}/ldsc.py"] + sys.argv[2:]
sys.path.insert(0, ldsc_dir)
import ldscore.parse as ps  # noqa: E402

src = inspect.getsource(ps.annot)
fixed = src.replace("get_present_chrs(fh, num+1)", "get_present_chrs(fh_list[-1], num+1)")
assert fixed != src, "ldscore.parse.annot changed; check the fix"
exec(compile(fixed, ps.__file__, "exec"), ps.__dict__)
runpy.run_path(sys.argv[0], run_name="__main__")
