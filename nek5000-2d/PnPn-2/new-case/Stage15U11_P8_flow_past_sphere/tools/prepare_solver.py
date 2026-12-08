#!/usr/bin/env python3
"""U6 source is already present, pinned to executed U5 + audited changes.
Only copy hash-pinned original FAST utility files. Never modify the input case.
"""
import configparser,hashlib,json,shutil,sys,os
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
HELPERS={
 'audit_mpi_gate.py':'23805f3520c0a449b66bb8710c89127cf5036ee65248e1242ed89b930e385a45',
 'select_candidate.py':'b35b2a08a87c96b64bb9bc1f52a9a5e805997f6086c5018d0220d594e0103fde',
 'postprocess.py':'4d58ec213808cb94a4fb2179e026951e72eb1a16c5504594a04872314a36beb5',
 'surface_gl1024_mu.txt':'b3e192693455230c849689187c90798f3fb5a8c021dd4f46bcd776fb80598ddd'}
def config():
 m=json.loads((ROOT/'CASE_META.json').read_text());p=configparser.ConfigParser();p.read(ROOT/'set.par')
 g=p['GENERAL'];pt=p['PROBLEMTYPE'];v=p['VELOCITY']
 assert (m['P'],m['pressure_degree'],m['harmonic_order'],m['MPI_ranks'],m['graddiv_eta'])==(8,6,8,32,4)
 assert m['dt']==2e-5 and m['increment_rtol']==1e-10
 assert g['timeStepper'].upper()=='BDF2' and g['variableDt'].lower()=='no' and g['stopAt'].lower()=='numsteps'
 assert g.getfloat('dt')==2e-5 and g.getint('numSteps')==40000 and g.getint('writeInterval')==10000
 assert g.getboolean('writeDoublePrecision') and g.getint('writeNFiles')==1
 assert pt['equation'].lower()=='incompns' and pt.getboolean('axiSymmetry') and not pt.getboolean('swirl')
 assert v.getfloat('density')==1. and v.getfloat('viscosity')==1e-4
 start=int(m['start_step']);end=start+int(m['benchmark_steps']);assert (start,end)==(4000,40000),'U11 requires the 36000-step continuation window'
 return m,start,end

def main():
 m,start,end=config();fast=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else (ROOT/m['fast_dir']).resolve()
 for name,h in HELPERS.items():
  f=fast/name
  if hashlib.sha256(f.read_bytes()).hexdigest()!=h:raise ValueError('Original FAST utility hash mismatch: '+str(f))
  shutil.copy2(f,ROOT/name)
 (ROOT/'HELPER_SHA256SUMS.txt').write_text(''.join(f'{h}  {n}\n' for n,h in HELPERS.items()))
 (ROOT/'window.txt').write_text(f'{start} {end}\n')
 (ROOT/'checkpoint_path.txt').write_text(str(Path(os.environ.get('CHECKPOINT_DIR',str(ROOT/m['checkpoint_dir']))).resolve())+'\n')
 print('Prepared verified U11 case with prepackaged Fortran sources; original physics preserved.')
if __name__=='__main__':main()
