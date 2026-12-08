from pathlib import Path
import tempfile,subprocess
root=Path(__file__).resolve().parents[1]
src=root/'core/physalis';flags=['gfortran','-O2','-g','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','-fno-fast-math']
with tempfile.TemporaryDirectory() as d:
 for f in ['stage14_fgmres.f90','stage15u6_predict.f90']:
  subprocess.run(flags+['-c',str(src/f)],cwd=d,check=True)
 subprocess.run(flags+[str(root/'tests/test_u6.f90'),'stage14_fgmres.o','stage15u6_predict.o','-o','test'],cwd=d,check=True)
 subprocess.run([str(Path(d)/'test')],cwd=d,check=True)
