"""Instructor tool. Turn the antechamber files for equilenin into OpenMM input.

Reads   EQU.prepi   atom names, GAFF types, partial charges
        EQU.mol2    bonds
        EQU.frcmod  parameters missing from the base GAFF set
        a Boltz-2 holo model, for the CCD atom names students will meet
Writes  EQU.xml          force field: atom types, residue template, parameters
        EQU_residue.xml  bond and hydrogen definitions in CCD names, read by
                         Topology.loadBondDefinitions and
                         Modeller.loadHydrogenDefinitions

Every bonded term is looked up the way tleap does it: frcmod before the base
set, an exact torsion before a wildcard one. Only terms that occur in the
molecule are written, so EQU.xml is self-contained and needs nothing beyond
OpenMM on the student side.

usage: python make_equ_openmm.py PARAM_DIR HOLO_CIF OUT_DIR [GAFF_XML]
"""
import sys, math, itertools
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np, networkx as nx
from Bio.PDB import MMCIFParser

param_dir, holo_cif, out_dir = map(Path, sys.argv[1:4])
gaff_xml = Path(sys.argv[4]) if len(sys.argv) > 4 else None
if gaff_xml is None:
    import openmmforcefields
    gaff_xml = Path(openmmforcefields.__file__).parent / "ffxml/amber/gaff/ffxml/gaff-1.81.xml"
RES, PFX = "EQU", "EQU-"
KCAL = 4.184

# ---------------------------------------------------------------- molecule
atoms = []                                   # (name, gaff type, charge)
for line in (param_dir / "EQU.prepi").read_text().splitlines():
    f = line.split()
    if len(f) == 11 and f[0].isdigit() and f[1] != "DUMM":
        atoms.append((f[1], f[2], float(f[10])))
name_type = {n: t for n, t, _ in atoms}
mol2 = (param_dir / "EQU.mol2").read_text()
m_atoms = mol2.split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>")[0].strip().splitlines()
m_names = [l.split()[1] for l in m_atoms]
bonds = []
for l in mol2.split("@<TRIPOS>BOND")[1].split("@<TRIPOS>")[0].strip().splitlines():
    i, j = int(l.split()[1]), int(l.split()[2])
    bonds.append((m_names[i - 1], m_names[j - 1]))
assert set(m_names) == set(name_type), "prepi and mol2 disagree on atom names"

G = nx.Graph(); G.add_nodes_from(name_type); G.add_edges_from(bonds)
elem = {n: ("H" if t.startswith("h") else t[0].upper()) for n, t in name_type.items()}

# ---------------------------------------------------------------- CCD names from the Boltz-2 model
st = MMCIFParser(QUIET=True).get_structure("m", holo_cif)
lig = [r for r in st.get_residues() if r.resname == RES][0]
ccd = {a.get_id(): (a.element.upper(), a.coord) for a in lig}
Hc = nx.Graph(); Hc.add_nodes_from(ccd)
for (a, (ea, xa)), (b, (eb, xb)) in itertools.combinations(ccd.items(), 2):
    if np.linalg.norm(xa - xb) < 1.75:
        Hc.add_edge(a, b)
heavy = G.subgraph([n for n in G if elem[n] != "H"])
nx.set_node_attributes(heavy, {n: elem[n] for n in heavy}, "e")
nx.set_node_attributes(Hc, {n: e for n, (e, _) in ccd.items()}, "e")
gm = nx.algorithms.isomorphism.GraphMatcher(heavy, Hc, node_match=lambda a, b: a["e"] == b["e"])
maps = list(gm.isomorphisms_iter())
assert len(maps) == 1, f"{len(maps)} heavy-atom mappings, expected exactly one"
to_ccd = dict(maps[0])

# hydrogens are named after their parent, H2 on C2, H17A and H17B on C17
for parent in [n for n in G if elem[n] != "H"]:
    hs = sorted(h for h in G[parent] if elem[h] == "H")
    num = "".join(ch for ch in to_ccd[parent] if ch.isdigit())
    for k, h in enumerate(hs):
        to_ccd[h] = f"H{num}" + ("ABC"[k] if len(hs) > 1 else "")
assert len(set(to_ccd.values())) == len(to_ccd)

# ---------------------------------------------------------------- parameters, base set
base = ET.parse(gaff_xml).getroot()
b_mass = {t.get("class"): float(t.get("mass")) for t in base.iter("Type")}
b_bond = {frozenset([e.get("class1"), e.get("class2")]) if e.get("class1") != e.get("class2") else frozenset([e.get("class1")]):
          (float(e.get("length")), float(e.get("k"))) for e in base.find("HarmonicBondForce")}
b_angle = {}
for e in base.find("HarmonicAngleForce"):
    a, b, c = e.get("class1"), e.get("class2"), e.get("class3")
    b_angle[(a, b, c)] = b_angle[(c, b, a)] = (float(e.get("angle")), float(e.get("k")))
def terms(e):
    out, i = [], 1
    while e.get(f"periodicity{i}") is not None:
        out.append((int(e.get(f"periodicity{i}")), float(e.get(f"phase{i}")), float(e.get(f"k{i}")))); i += 1
    return out
b_proper, b_improper = {}, []
for e in base.find("PeriodicTorsionForce"):
    key = tuple(e.get(f"class{i}") for i in range(1, 5))
    if e.tag == "Proper":
        b_proper[key] = b_proper.get(key, []) + terms(e)
    else:
        b_improper.append((key, terms(e)))
b_lj = {a.get("class"): (float(a.get("sigma")), float(a.get("epsilon"))) for a in base.find("NonbondedForce").iter("Atom")}
b_type_of_class = {t.get("class"): t.get("name") for t in base.iter("Type")}

# ---------------------------------------------------------------- parameters, frcmod
f_mass, f_bond, f_angle, f_proper, f_improper, f_lj = {}, {}, {}, {}, [], {}
sect = None
for raw in (param_dir / "EQU.frcmod").read_text().splitlines()[1:]:
    head = raw.strip().upper()
    if head in ("MASS", "BOND", "ANGLE", "ANGL", "DIHE", "IMPROPER", "IMPR", "NONBON", "NONB"):
        sect = head[:4]; continue
    if not raw.strip():
        continue
    if sect == "MASS":
        f_mass[raw.split()[0]] = float(raw.split()[1])
    elif sect == "NONB":
        t, r, eps = raw.split()[:3]
        f_lj[t] = (2 * float(r) / 2 ** (1 / 6) / 10, float(eps) * KCAL)
    else:
        n = {"BOND": 2, "ANGL": 3, "DIHE": 4, "IMPR": 4}[sect]
        key = tuple(x.strip() for x in raw[: 3 * n - 1].split("-"))
        v = raw[3 * n - 1 :].split()
        if sect == "BOND":
            f_bond[frozenset(key)] = (float(v[1]) / 10, 2 * float(v[0]) * KCAL * 100)
        elif sect == "ANGL":
            f_angle[key] = f_angle[key[::-1]] = (math.radians(float(v[1])), 2 * float(v[0]) * KCAL)
        elif sect == "DIHE":
            idivf, pk, phase, pn = float(v[0]), float(v[1]), float(v[2]), float(v[3])
            f_proper.setdefault(key, []).append((int(abs(pn)), math.radians(phase), pk / idivf * KCAL))
        elif sect == "IMPR":
            pk, phase, pn = float(v[0]), float(v[1]), float(v[2])
            f_improper.append((key, [(int(abs(pn)), math.radians(phase), pk * KCAL)]))

# ---------------------------------------------------------------- look up every term in the molecule
T = name_type
used = sorted(set(T.values()))
missing = []
out_bonds = {}
for a, b in G.edges():
    k = frozenset([T[a], T[b]])
    p = f_bond.get(k) or b_bond.get(k)
    if p is None: missing.append(("bond", T[a], T[b]))
    else: out_bonds[tuple(sorted([T[a], T[b]]))] = p
out_angles = {}
for j in G:
    for i, k in itertools.combinations(sorted(G[j]), 2):
        key = (T[i], T[j], T[k])
        p = f_angle.get(key) or b_angle.get(key)
        if p is None: missing.append(("angle",) + key)
        else: out_angles[min(key, key[::-1])] = p
def proper_lookup(key):
    for table in (f_proper, b_proper):                         # exact first, frcmod before base
        for k in (key, key[::-1]):
            if k in table: return table[k]
    for table, X in ((f_proper, "X"), (b_proper, "")):         # then the wildcard X-b-c-X
        for k in ((X, key[1], key[2], X), (X, key[2], key[1], X)):
            if k in table: return table[k]
    return None
out_propers = {}
n_dihedrals = 0
for j, k in G.edges():
    for i in G[j]:
        for l in G[k]:
            if i in (j, k) or l in (j, k) or i == l: continue
            n_dihedrals += 1
            key = (T[i], T[j], T[k], T[l])
            p = proper_lookup(key)
            if p is None: missing.append(("proper",) + key)
            else: out_propers[min(key, key[::-1])] = p
out_impropers = {}
n_imp_centres = 0
for c in G:
    if len(G[c]) != 3: continue
    outer = [T[n] for n in G[c]]
    best = None
    for src, table, X in (("frcmod", f_improper, "X"), ("base", b_improper, "")):
        for key, tm in table:
            if src == "frcmod": centre, rest = key[2], [key[0], key[1], key[3]]
            else:               centre, rest = key[0], [key[1], key[2], key[3]]
            if centre != T[c]: continue
            for perm in itertools.permutations(outer):
                if all(r in (X, o) for r, o in zip(rest, perm)):
                    spec = sum(r != X for r in rest)
                    if best is None or spec > best[0]:
                        best = (spec, perm, tm)
                    break
    if best is None: continue
    n_imp_centres += 1
    out_impropers[(T[c],) + tuple(best[1])] = best[2]

if missing:
    sys.exit("missing parameters:\n" + "\n".join(map(str, sorted(set(missing)))))

# ---------------------------------------------------------------- write EQU.xml
f = lambda x: f"{x:.10g}"
ff = ET.Element("ForceField")
ET.SubElement(ff, "Info").append(ET.Comment(f" equilenin, GAFF types from EQU.prepi, base {gaff_xml.name} + EQU.frcmod "))
at = ET.SubElement(ff, "AtomTypes")
for t in used:
    mass = f_mass.get(t, b_mass.get(t))
    ET.SubElement(at, "Type", name=PFX + t, **{"class": PFX + t}, element=elem[[n for n in T if T[n] == t][0]], mass=f(mass))
rs = ET.SubElement(ET.SubElement(ff, "Residues"), "Residue", name=RES)
for n, t, q in atoms:
    ET.SubElement(rs, "Atom", name=to_ccd[n], type=PFX + t, charge=f(q))
for a, b in bonds:
    ET.SubElement(rs, "Bond", atomName1=to_ccd[a], atomName2=to_ccd[b])
hb = ET.SubElement(ff, "HarmonicBondForce")
for (a, b), (r0, k) in sorted(out_bonds.items()):
    ET.SubElement(hb, "Bond", class1=PFX + a, class2=PFX + b, length=f(r0), k=f(k))
ha = ET.SubElement(ff, "HarmonicAngleForce")
for (a, b, c), (t0, k) in sorted(out_angles.items()):
    ET.SubElement(ha, "Angle", class1=PFX + a, class2=PFX + b, class3=PFX + c, angle=f(t0), k=f(k))
pt = ET.SubElement(ff, "PeriodicTorsionForce", ordering="amber")
def tors(tag, key, tm):
    e = ET.SubElement(pt, tag, **{f"class{i+1}": PFX + c for i, c in enumerate(key)})
    for i, (pn, ph, k) in enumerate(tm, 1):
        e.set(f"periodicity{i}", str(pn)); e.set(f"phase{i}", f(ph)); e.set(f"k{i}", f(k))
for key, tm in sorted(out_propers.items()): tors("Proper", key, tm)
for key, tm in sorted(out_impropers.items()): tors("Improper", key, tm)
nb = ET.SubElement(ff, "NonbondedForce", coulomb14scale=f(1 / 1.2), lj14scale="0.5")
ET.SubElement(nb, "UseAttributeFromResidue", name="charge")
for t in used:
    s, e = f_lj.get(t) or b_lj[t]
    ET.SubElement(nb, "Atom", type=PFX + t, sigma=f(s), epsilon=f(e))
ET.indent(ff)
out_dir.mkdir(parents=True, exist_ok=True)
ET.ElementTree(ff).write(out_dir / "EQU.xml", xml_declaration=False)

# ---------------------------------------------------------------- write EQU_residue.xml
rr = ET.Element("Residues")
r = ET.SubElement(rr, "Residue", name=RES)
for a, b in bonds:
    ET.SubElement(r, "Bond", **{"from": to_ccd[a], "to": to_ccd[b]})
for n, t, q in atoms:
    if elem[n] == "H":
        parent = [p for p in G[n]][0]
        ET.SubElement(r, "H", name=to_ccd[n], parent=to_ccd[parent])
ET.indent(rr)
ET.ElementTree(rr).write(out_dir / "EQU_residue.xml")

# ---------------------------------------------------------------- report
qsum = sum(q for _, _, q in atoms)
print(f"atoms {len(atoms)} ({sum(elem[n]=='H' for n in G)} H), bonds {G.number_of_edges()}, "
      f"angles {sum(len(G[j])*(len(G[j])-1)//2 for j in G)}, dihedrals {n_dihedrals}, improper centres {n_imp_centres}")
print(f"unique terms written: {len(out_bonds)} bonds, {len(out_angles)} angles, {len(out_propers)} propers, {len(out_impropers)} impropers")
print(f"net charge {qsum:+.4f}")
print("antechamber -> CCD:", ", ".join(f"{a}->{b}" for a, b in to_ccd.items() if elem[a] != "H"))
