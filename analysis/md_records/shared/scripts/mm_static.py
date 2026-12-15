"""Static CHARMM/PSF coverage and source-derived offline HMR; no engine execution."""
from pathlib import Path
import re,csv,json,hashlib
from collections import defaultdict,Counter
import numpy as np
R=Path(__file__).resolve().parents[2];F=R/'shared/forcefield'
PARAM_FILES=[F/n for n in ['par_all36m_prot.prm','par_all36_cgenff.prm','toppar_water_ions.str','fmc-alltoppar-09072026_port.str','fmc_missing_dihedrals_review_candidate.str']]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(p,rows):
 if not rows:return
 with Path(p).open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def parse_psf(p):
 lines=Path(p).read_text().splitlines();i=next(i for i,x in enumerate(lines) if '!NATOM' in x);n=int(lines[i].split()[0]);atoms=[]
 for line in lines[i+1:i+n+1]:
  f=line.split();atoms.append(dict(index=int(f[0])-1,seg=f[1],resid=int(f[2]),resname=f[3],name=f[4],type=f[5],charge=float(f[6]),mass=float(f[7])))
 terms={}
 for tag,width in [('NBOND',2),('NTHETA',3),('NPHI',4),('NIMPHI',4),('NCRTERM',8)]:
  hit=[j for j,x in enumerate(lines) if '!'+tag in x]
  if not hit:terms[tag]=np.zeros((0,width),int);continue
  j=hit[0];count=int(lines[j].split()[0]);v=[]
  for line in lines[j+1:]:
   if len(v)>=count*width:break
   v.extend(map(int,line.split()))
  assert len(v)>=count*width;terms[tag]=np.array(v[:count*width],int).reshape(-1,width)-1
 return atoms,terms,lines,i

def hmr(normal,output,reportdir):
 atoms,terms,lines,head=parse_psf(normal);mass=np.array([a['mass'] for a in atoms]);new=mass.copy();adj=defaultdict(list)
 for a,b in terms['NBOND']:adj[a].append(b);adj[b].append(a)
 changes=[]
 for a in atoms:
  i=a['index']
  if a['seg']!='PROA' or a['name'].startswith('H'):continue
  hs=[j for j in adj[i] if atoms[j]['name'].startswith('H') and atoms[j]['type'].startswith('H')]
  if not hs:continue
  assert all(len(adj[j])==1 and abs(mass[j]-1.008)<1e-6 for j in hs),'not normal input hydrogen masses'
  factor=2. if len(hs)==1 else 3.;new[hs]=mass[hs]*factor;new[i]=mass[i]-sum(new[hs]-mass[hs]);assert new[i]>4,'invalid light heavy atom'
  before=float(mass[[i]+hs].sum());after=float(new[[i]+hs].sum());assert abs(before-after)<1e-9
  changes.append(dict(heavy_index0=i,resid=a['resid'],resname=a['resname'],heavy_name=a['name'],nH=len(hs),factor=factor,heavy_mass_before=mass[i],heavy_mass_after=new[i],H_indices0=';'.join(map(str,hs)),each_H_mass_after=new[hs[0]],group_total_before=before,group_total_after=after))
 assert abs(mass.sum()-new.sum())<1e-8
 for k,a in enumerate(atoms):
  if a['seg']!='PROA':assert mass[k]==new[k]
  line=lines[head+1+k];tok=list(re.finditer(r'\S+',line));m=tok[7];lines[head+1+k]=line[:m.start()]+f'{new[k]:.6f}'.rjust(m.end()-m.start())+line[m.end():]
 Path(output).write_text('\n'.join(lines)+'\n');aa,_,_,_=parse_psf(output);assert np.max(abs(new-np.array([a['mass'] for a in aa])))<1e-6
 table(Path(reportdir)/'HMR_groups.csv',changes);table(Path(reportdir)/'HMR_atom_masses.csv',[dict(index0=i,seg=a['seg'],resid=a['resid'],resname=a['resname'],name=a['name'],mass_normal=mass[i],mass_HMR=new[i],difference=new[i]-mass[i]) for i,a in enumerate(atoms)])
 return dict(HMR_applied=True,method='offline PSF; equivalent XHn repartition to source setup_mass_repartitioning',ratio=3,ratio_xh1=2,target='PROA solute including FMC',total_mass_before=float(mass.sum()),total_mass_after=float(new.sum()),mass_error=float(new.sum()-mass.sum()),heavy_min_mass=float(min(new[i] for i,a in enumerate(atoms) if not a['name'].startswith('H'))),protein_H_masses=sorted(set(new[i] for i,a in enumerate(atoms) if a['seg']=='PROA' and a['name'].startswith('H'))),water_and_ions_unchanged=True,groups=len(changes),engine_hydrogen_mr='NO to prevent applying HMR twice; preprocessed PSF used from minimization onward')

def parameters():
 records={k:[] for k in ['BONDS','ANGLES','DIHEDRALS','IMPROPER','CMAP','NONBONDED']};aliases={'BOND':'BONDS','ANGLE':'ANGLES','DIHEDRAL':'DIHEDRALS','IMPROPERS':'IMPROPER','NONBOND':'NONBONDED'};width={'BONDS':2,'ANGLES':3,'DIHEDRALS':4,'IMPROPER':4,'CMAP':8,'NONBONDED':1}
 for p in PARAM_FILES:
  mode=None
  for line_no,line in enumerate(p.read_text().splitlines(),1):
   t=line.split('!')[0].split()
   if not t or t[0].startswith('*'):continue
   key=aliases.get(t[0].upper(),t[0].upper())
   if key in records and (len(t)==1 or key=='NONBONDED' and t[0].upper()=='NONBONDED'):mode=key;continue
   if key in ['END','NBFIX','HBOND']:mode=None;continue
   if mode is None:continue
   w=width[mode]
   if len(t)<w+1:continue
   try:
    float(t[w])
    if mode!='CMAP' and mode!='NONBONDED':float(t[w+1])
   except (ValueError,IndexError):continue
   # Exclude numeric CMAP grid lines and nonbonded control keywords.
   if not all(re.match(r'^[A-Za-z][A-Za-z0-9_+*-]*$',v) for v in t[:w]):continue
   records[mode].append(dict(types=tuple(v.upper() for v in t[:w]),file=p.name,line=line_no,values=t[w:]))
 return records

def coverage(psf,outdir,records=None):
 atoms,terms,_,_=parse_psf(psf);rec=records or parameters();types=[a['type'].upper() for a in atoms];summary=[];unique=[];unmatched=[]
 widths={'NBOND':'BONDS','NTHETA':'ANGLES','NPHI':'DIHEDRALS','NIMPHI':'IMPROPER','NCRTERM':'CMAP'}
 cache={};indexes={section:defaultdict(list) for section in widths.values()}
 for section in indexes:
  for r in rec[section]:indexes[section][r['types']].append(r)
 for tag,section in widths.items():
  count=Counter(tuple(types[i] for i in ids) for ids in terms[tag]);miss=0
  for ty,n in count.items():
   exact=indexes[section].get(ty,[])+(indexes[section].get(ty[::-1],[]) if ty!=ty[::-1] else []);matches=exact;mode='exact'
   if not matches and section=='DIHEDRALS':matches=[r for r in rec[section] if r['types'][0]==r['types'][3]=='X' and r['types'][1:3] in [ty[1:3],ty[1:3][::-1]]];mode='X-B-C-X'
   if not matches and section=='IMPROPER':
    # GENESIS priority XBCD, XXCD, AXXD; source predicate, not arbitrary permutations.
    for klass in [1,2,3]:
     def ok(r):
      t=r['types']
      if klass==1:return t[0]=='X' and 'X' not in t[1:] and (ty[1:]==t[1:] or ty[1:]==t[1:][::-1])
      if klass==2:return t[:2]==('X','X') and 'X' not in t[2:] and ty[2:] in [t[2:],t[2:][::-1]]
      return t[1:3]==('X','X') and t[0]!='X' and t[3]!='X' and (ty[0],ty[3]) in [(t[0],t[3]),(t[3],t[0])]
     matches=[r for r in rec[section] if ok(r)]
     if matches:mode=f'improper wildcard class{klass}';break
   if not matches:miss+=n;unmatched.append(dict(section=section,types='-'.join(ty),instances=n))
   unique.append(dict(section=section,types='-'.join(ty),instances=n,match_mode=mode if matches else 'UNMATCHED',matching_records=len(matches),parameter_records=';'.join(f"{r['file']}:{r['line']}:{','.join(r['values'])}" for r in matches)))
  summary.append(dict(section=section,PSF_instances=len(terms[tag]),unique_type_tuples=len(count),unmatched_instances=miss))
 nbtypes={r['types'][0] for r in rec['NONBONDED']};missing=set(types)-nbtypes
 for t in sorted(missing):unmatched.append(dict(section='NONBONDED',types=t,instances=types.count(t)))
 summary.append(dict(section='NONBONDED',PSF_instances=len(atoms),unique_type_tuples=len(set(types)),unmatched_instances=sum(types.count(t) for t in missing)))
 table(Path(outdir)/'parameter_coverage.csv',summary);table(Path(outdir)/'parameter_type_assignments.csv',unique)
 if unmatched:table(Path(outdir)/'UNMATCHED_parameters.csv',unmatched)
 return dict(all_required_bonded_and_nonbonded_types_found=not unmatched,unmatched=unmatched,counts=summary,scope='static source-informed coverage; no GENESIS energy/setup executed; no historical FF reproduction audit')
