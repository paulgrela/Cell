# Creates an AMBER topology of a small peptide (first residues of chain A of 117E) and reference energies and forces computed by OpenMM.
import sys, json
import openmm as mm, openmm.app as app, openmm.unit as u
import parmed as pmd
src = sys.argv[1]; nres = int(sys.argv[2]); out = sys.argv[3]
import numpy as np
lines = [l for l in open(src) if l.startswith('ATOM') and l[21] == 'A' and l[16] in ' A']
resids = []
for l in lines:
    if not resids or resids[-1] != l[22:27]: resids.append(l[22:27])
first = resids[len(resids) - nres] if nres < len(resids) else resids[0]
frag = [l for l in lines if resids.index(l[22:27]) >= resids.index(first)]
last = [l for l in frag if l[22:27] == resids[-1]]
xyz = {l[12:16].strip(): np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]) for l in last}
if 'OXT' not in xyz:
    # the structure has no second oxygen of the C-terminal carboxyl group: it is placed in the plane CA-C-O
    d = (xyz['C'] - xyz['CA']) / np.linalg.norm(xyz['C'] - xyz['CA']) + (xyz['C'] - xyz['O']) / np.linalg.norm(xyz['C'] - xyz['O'])
    p = xyz['C'] + 1.25 * d / np.linalg.norm(d)
    c = [l for l in last if l[12:16].strip() == 'O'][0]
    frag.append(c[:12] + ' OXT' + c[16:30] + '%8.3f%8.3f%8.3f' % tuple(p) + c[54:])
open(out + '_heavy.pdb', 'w').write(''.join(frag) + 'END\n')
pdb = app.PDBFile(out + '_heavy.pdb')
mod = app.Modeller(pdb.topology, pdb.positions)
ff = app.ForceField('amber14-all.xml')
mod.addHydrogens(ff, pH=7.4)
system = ff.createSystem(mod.topology, nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False, removeCMMotion=False)
struct = pmd.openmm.load_topology(mod.topology, system, xyz=mod.positions)
struct.save(out + '.prmtop', overwrite=True); struct.save(out + '.inpcrd', overwrite=True)
app.PDBFile.writeFile(mod.topology, mod.positions, open(out + '_allatoms.pdb', 'w'))
# reference: reload the prmtop with OpenMM so that both programs read exactly the same file
prm = app.AmberPrmtopFile(out + '.prmtop'); crd = app.AmberInpcrdFile(out + '.inpcrd')
system = prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, removeCMMotion=False)
for i, f in enumerate(system.getForces()): f.setForceGroup(i)
ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName('Reference'))
ctx.setPositions(crd.positions)
res = {}
for i, f in enumerate(system.getForces()):
    e = ctx.getState(getEnergy=True, groups={i}).getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
    res[f.__class__.__name__] = res.get(f.__class__.__name__, 0.0) + e
st = ctx.getState(getEnergy=True, getForces=True)
res['Total'] = st.getPotentialEnergy().value_in_unit(u.kilocalories_per_mole)
forces = st.getForces(asNumpy=True).value_in_unit(u.kilocalories_per_mole / u.angstrom)
with open(out + '_reference.txt', 'w') as fo:
    fo.write('%d\n' % len(forces))
    for k in ('HarmonicBondForce', 'HarmonicAngleForce', 'PeriodicTorsionForce', 'NonbondedForce', 'Total'):
        fo.write('%s %.10f\n' % (k, res.get(k, 0.0)))
    for f in forces: fo.write('%.10f %.10f %.10f\n' % (f[0], f[1], f[2]))
print(json.dumps(res, indent=1)); print('atoms', len(forces))
