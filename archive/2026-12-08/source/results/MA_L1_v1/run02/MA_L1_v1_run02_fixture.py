"""Nonproject fixture only. Does not call main or read project expression."""
import importlib.util,inspect,io,json,sys
from pathlib import Path
script=Path(__file__).with_name('MA_L1_v1_run02_execute.py')
spec=importlib.util.spec_from_file_location('ma_l1_executor_fixture',script)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
result=mod.correction_fixture()
signature=inspect.signature(mod.plt.Axes.boxplot)
assert 'labels' in signature.parameters
fig,ax=mod.plt.subplots()
ax.boxplot([[0,1,2],[1,2,3]],labels=['fixture_A','fixture_B'],showfliers=False)
png=io.BytesIO();fig.savefig(png,format='png');mod.plt.close(fig)
assert png.getvalue().startswith(b'\x89PNG')
result.append(dict(test='nonproject_boxplot_smoke',passed=True,png_bytes=len(png.getvalue())))
print(json.dumps(dict(python=sys.executable,matplotlib=mod.matplotlib.__version__,boxplot_signature=str(signature),matrix_read=False,tests=result),indent=2))
