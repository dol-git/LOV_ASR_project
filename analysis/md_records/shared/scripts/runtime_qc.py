"""Post-run technical QC; used only after the user executes a workflow on the GPU workstation."""
from mm_static import *
from binary_io import read_restart
import re,warnings
import MDAnalysis as mda
warnings.filterwarnings('ignore',category=DeprecationWarning)
def qc(d,stage,st,logpath=None,inputpath=None,output_prefix=None):
 prefix=output_prefix or stage;log=Path(logpath or d/f'logs/{prefix}.log');rst=d/f'restarts/{prefix}_latest.rst';dcd=d/f'trajectories/{prefix}.dcd';text=log.read_text(errors='replace');checks={};check=lambda k,v:checks.update({k:bool(v)})
 check('version_2p2p0',re.search(r'version\s*[=:]?\s*2\.2\.0\b',text,re.I) is not None);check('GPU_build_banner',re.search(r'nonbonding\s*=\s*GPU',text,re.I) is not None);check('normal_completion','[STEP6]' in text and 'total time' in text.lower());check('no_fatal_or_nonfinite_log',re.search(r'(?i)(error_msg|MPI_ABORT|segmentation fault|\bNaN\b|\bInfinity\b|(?:SHAKE|RATTLE|SETTLE).*(?:fail|not converg))',text) is None)
 head=None;energies=[]
 for line in text.splitlines():
  if not line.startswith('INFO:'):continue
  values=line.split()[1:]
  if values and values[0]=='STEP':head=values
  elif head and len(values)==len(head):
   try:energies.append(dict(zip(head,map(float,values))))
   except ValueError:pass
 check('energy_records_finite',bool(energies) and all(np.isfinite(list(r.values())).all() for r in energies));check('final_local_step',bool(energies) and int(energies[-1]['STEP'])==st['nsteps'])
 x,box,fields=read_restart(rst);atoms,terms,_,_=parse_psf(d/'system/system_hmr.psf');check('restart_atom_count',len(x)==len(atoms));check('restart_type',int(fields['rstfile_type'][0])==(2 if st['timestep_ps'] else 1))
 u=mda.Universe(str(d/'system/system_hmr.psf'),str(dcd));expected=st['nsteps']//st['trajectory_period_steps'];check('DCD_expected_frame_count',len(u.trajectory)==expected);maxbond=0.;frames=0
 protb=np.array([(i,j) for i,j in terms['NBOND'] if atoms[i]['seg']=='PROA' and atoms[j]['seg']=='PROA'],int);fm={a['name']:a['index'] for a in atoms if a['resname']=='FMC'};link=[]
 for ts in u.trajectory:
  frames+=1;check('finite_frames',checks.get('finite_frames',True) and np.isfinite(ts.positions).all());b=ts.dimensions[:3];dx=ts.positions[protb[:,0]]-ts.positions[protb[:,1]];dx-=b*np.rint(dx/b);maxbond=max(maxbond,float(np.linalg.norm(dx,axis=1).max()));v=ts.positions[fm['SG']]-ts.positions[fm['C4A']];v-=b*np.rint(v/b);link.append(float(np.linalg.norm(v)))
 err=u.atoms.positions.astype(float)-x;err-=box*np.rint(err/box);maxerr=float(abs(err).max());check('last_DCD_matches_restart',maxerr<.002);check('bonds_not_broken',maxbond<3);check('FMC_link_sanity',min(link)>1.5 and max(link)<2.2)
 if st['timestep_ps']:
  temps=np.array([r['TEMPERATURE'] for r in energies if 'TEMPERATURE' in r]);check('temperature_broad_sanity',len(temps)>0 and np.all((temps>100)&(temps<500)) and 250<float(temps[-max(1,len(temps)//5):].mean())<350)
 result=dict(stage=stage,passed=all(checks.values()),checks=checks,frames=frames,max_protein_bond_A=maxbond,FMC_link_min_A=min(link),FMC_link_max_A=max(link),restart_DCD_error_A=maxerr,restart_sha256=sha(rst),DCD_sha256=sha(dcd),log_sha256=sha(log),input_sha256=sha(inputpath or d/st['input']),scope='broad technical sanity only, not force-field validity, equilibrium or convergence')
 (d/'validation'/f'{prefix}_runtime_qc.json').write_text(json.dumps(result,indent=2));assert result['passed'],json.dumps(result,indent=2);return result

if __name__=='__main__':
 import sys,configparser
 system,stage=sys.argv[1:3];d=R/system;c=configparser.ConfigParser(interpolation=None,inline_comment_prefixes=('#',));c.read(d/f'inputs/{stage}.inp');dy=c['DYNAMICS'];st=dict(input=f'inputs/{stage}.inp',nsteps=int(dy['nsteps']),timestep_ps=float(dy['timestep']),trajectory_period_steps=int(dy['crdout_period']));qc(d,stage,st);print('Technical QC passed:',system,stage)
