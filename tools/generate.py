"""
Generates the card decks for OrgoSwipe.

Every card is a skeletal (line-angle) drawing with wedge/dash bonds. The wedges
are placed randomly (any substituent, toward or away from the viewer, explicit H
sometimes drawn, random rotation/reflection of the layout), and then the stereo
that the *drawing itself* encodes is read back and checked against the intended
molecule, so the answer key always matches what is on screen.

Usage:  python3 tools/generate.py   (writes app/data.js and app/mol.css)
"""
import json, math, random, re, hashlib
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDepictor, rdCIPLabeler
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Geometry import Point3D

RDLogger.DisableLog("rdApp.*")
rng = random.Random(20261210)
rdDepictor.SetPreferCoordGen(False)

W, H = 320, 280
CW, CCW = Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW

# ---------------------------------------------------------------- helpers

def iso(m):
    return Chem.MolToSmiles(Chem.RemoveHs(m), isomericSmiles=True)

def potential_centers(m):
    return [a for a, _ in Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                                     useLegacyImplementation=False)]

def mirror(m):
    mm = Chem.Mol(m)
    for a in mm.GetAtoms():
        t = a.GetChiralTag()
        if t == CW: a.SetChiralTag(CCW)
        elif t == CCW: a.SetChiralTag(CW)
    return mm

def is_chiral(m):
    """True/False, or None if SMILES and InChI disagree (card is dropped)."""
    mm = mirror(m)
    a = iso(m) != iso(mm)
    try:
        b = Chem.MolToInchi(m) != Chem.MolToInchi(mm)
    except Exception:
        return None
    return a if a == b else None

def cip_labels(m):
    m = Chem.Mol(m)
    rdCIPLabeler.AssignCIPLabels(m)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}

def neighbor_priorities(m, center):
    """Return {neighbor_idx: priority 1..4} (None if legacy ranks disagree with the CIP labeler)."""
    mh = Chem.Mol(m)
    Chem.AssignStereochemistry(mh, cleanIt=True, force=True)
    atom = mh.GetAtomWithIdx(center)
    nbrs = [(n.GetIdx(), int(n.GetProp("_CIPRank"))) for n in atom.GetNeighbors()]
    if len({r for _, r in nbrs}) != len(nbrs):
        return None
    legacy = atom.GetProp("_CIPCode") if atom.HasProp("_CIPCode") else None
    new = cip_labels(m).get(center)
    if legacy is None or new is None or legacy != new:
        return None
    nbrs.sort(key=lambda t: -t[1])
    return {idx: i + 1 for i, (idx, _) in enumerate(nbrs)}


# ---------------------------------------------------------------- drawing

def layout(m):
    rdDepictor.Compute2DCoords(m)
    conf = m.GetConformer()
    th = rng.uniform(0, 2 * math.pi)
    flip = rng.random() < 0.5
    c, s = math.cos(th), math.sin(th)
    for i in range(m.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        x, y = p.x, (-p.y if flip else p.y)
        conf.SetAtomPosition(i, Point3D(c * x - s * y, s * x + c * y, 0))


def crowded(m):
    """Reject layouts where two non-bonded atoms sit almost on top of each other."""
    conf = m.GetConformer()
    pts = [conf.GetAtomPosition(i) for i in range(m.GetNumAtoms())]
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if m.GetBondBetweenAtoms(i, j):
                continue
            if math.hypot(pts[i].x - pts[j].x, pts[i].y - pts[j].y) < 0.75:
                return True
    return False


def angle_between(conf, center, a, b):
    pc, pa, pb = (conf.GetAtomPosition(i) for i in (center, a, b))
    va = (pa.x - pc.x, pa.y - pc.y); vb = (pb.x - pc.x, pb.y - pc.y)
    d = math.atan2(va[0] * vb[1] - va[1] * vb[0], va[0] * vb[0] + va[1] * vb[1])
    return abs(math.degrees(d))


def choose_stereo_bonds(m, center, used, stereo_atoms):
    """Pick which bond(s) at `center` get a wedge/dash. Returns list of (nbr, kind)."""
    atom = m.GetAtomWithIdx(center)
    nbrs = [n.GetIdx() for n in atom.GetNeighbors()]
    conf = m.GetConformer()

    def ok(n):
        b = m.GetBondBetweenAtoms(center, n)
        return b.GetIdx() not in used and n not in stereo_atoms
    def score(n):  # prefer acyclic bonds to non-H heavy atoms less; random spice
        b = m.GetBondBetweenAtoms(center, n)
        return (0 if not b.IsInRing() else 1) + rng.random() * 0.9

    cand = [n for n in nbrs if ok(n)] or [n for n in nbrs
                                         if m.GetBondBetweenAtoms(center, n).GetIdx() not in used]
    if not cand:
        return None
    hs = [n for n in nbrs if m.GetAtomWithIdx(n).GetAtomicNum() == 1]
    kind = rng.choice(["wedge", "dash"])
    if len(nbrs) == 4 and hs:
        # explicit H drawn: classic wedge + dash on two adjacent bonds, or single bond to H
        h = hs[0]
        if rng.random() < 0.65:
            others = [n for n in nbrs if n != h and ok(n) and angle_between(conf, center, h, n) < 135]
            if others:
                o = rng.choice(others)
                return [(h, kind), (o, "dash" if kind == "wedge" else "wedge")]
        return [(h, kind)]
    if len(nbrs) == 4:
        # quaternary centre: wedge + dash on adjacent bonds
        cand.sort(key=score)
        first = cand[0]
        seconds = [n for n in cand[1:] if angle_between(conf, center, first, n) < 135]
        if seconds:
            return [(first, kind), (rng.choice(seconds), "dash" if kind == "wedge" else "wedge")]
        return [(first, kind)]
    cand.sort(key=score)
    return [(cand[0] if rng.random() < 0.7 else rng.choice(cand), kind)]


def apply_dirs(m, choices):
    """Build an RWMol where each stereo bond starts at its centre, with wedge/dash dirs."""
    rw = Chem.RWMol(m)
    for center, nbr, kind in choices:
        b = rw.GetBondBetweenAtoms(center, nbr)
        bt = b.GetBondType()
        if b.GetBeginAtomIdx() != center:
            rw.RemoveBond(center, nbr)
            rw.AddBond(center, nbr, bt)
            b = rw.GetBondBetweenAtoms(center, nbr)
        b.SetBondDir(Chem.BondDir.BEGINWEDGE if kind == "wedge" else Chem.BondDir.BEGINDASH)
    return rw.GetMol()


def read_back(drawn):
    """Molecule that a chemist would read from the drawing."""
    r = Chem.Mol(drawn)
    for a in r.GetAtoms():
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignChiralTypesFromBondDirs(r)
    Chem.AssignStereochemistry(r, cleanIt=True, force=True)
    return r


def depict(target, centers, explicit_h=(), fake=()):
    """Lay out + wedge `target` so the drawing encodes exactly `target`.
    centers: atoms that need stereo bonds; fake: non-stereogenic atoms to wedge anyway."""
    want = iso(target)
    for _attempt in range(30):
        m = Chem.Mol(target)
        if explicit_h:
            m = Chem.AddHs(m, onlyOnAtoms=list(explicit_h))
        layout(m)
        if crowded(m):
            continue
        used, choices, stereo_atoms = set(), [], set(centers) | set(fake)
        bad = False
        for c in list(centers) + list(fake):
            ch = choose_stereo_bonds(m, c, used, stereo_atoms)
            if not ch:
                bad = True; break
            for n, k in ch:
                used.add(m.GetBondBetweenAtoms(c, n).GetIdx())
                choices.append((c, n, k))
        if bad:
            continue
        # try flipping wedge<->dash per stereocentre until the drawing means `target`
        groups = list(centers)
        for mask in range(1 << len(groups)):
            ch2 = []
            for c, n, k in choices:
                if c in groups and (mask >> groups.index(c)) & 1:
                    k = "dash" if k == "wedge" else "wedge"
                ch2.append((c, n, k))
            drawn = apply_dirs(m, ch2)
            if iso(read_back(drawn)) == want:
                return drawn
    return None


STYLE_MAP = {}

def compact_svg(svg):
    body = svg.split("<!-- END OF HEADER -->", 1)[1].replace("</svg>", "").strip()
    body = re.sub(r"\s(class)='[^']*'", "", body)
    body = re.sub(r"\d+\.\d+", lambda mm: ("%.1f" % float(mm.group())).rstrip("0").rstrip("."), body)
    def sty(mm):
        s = mm.group(1)
        if s not in STYLE_MAP:
            STYLE_MAP[s] = "m%d" % len(STYLE_MAP)
        return "class='%s'" % STYLE_MAP[s]
    body = re.sub(r"style='([^']*)'", sty, body)
    body = re.sub(r"\n+", "", body)
    return body


def render(drawn):
    d = rdMolDraw2D.MolDraw2DSVG(W, H)
    o = d.drawOptions()
    o.clearBackground = False
    o.prepareMolsBeforeDrawing = False
    o.bondLineWidth = 2
    o.scaleBondWidth = False
    o.fixedBondLength = 64
    o.padding = 0.08
    o.multipleBondOffset = 0.18
    o.baseFontSize = 0.75
    pm = Chem.Mol(drawn)
    Chem.Kekulize(pm, clearAromaticFlags=False)
    d.DrawMolecule(pm)
    d.FinishDrawing()
    coords = [(round(d.GetDrawCoords(i).x, 1), round(d.GetDrawCoords(i).y, 1))
              for i in range(pm.GetNumAtoms())]
    return compact_svg(d.GetDrawingText()), coords


def open_dir(drawn, coords, idx):
    """Unit vector (screen coords) pointing into the largest empty gap around an atom."""
    p = coords[idx]
    angs = sorted(math.atan2(coords[n.GetIdx()][1] - p[1], coords[n.GetIdx()][0] - p[0])
                  for n in drawn.GetAtomWithIdx(idx).GetNeighbors())
    if not angs:
        return (0, -1)
    best, bdir = -1, 0
    for i, a in enumerate(angs):
        b = angs[(i + 1) % len(angs)] + (2 * math.pi if i == len(angs) - 1 else 0)
        if b - a > best:
            best, bdir = b - a, (a + b) / 2
    return (math.cos(bdir), math.sin(bdir))


def has_implicit_h(drawn, idx):
    return drawn.GetAtomWithIdx(idx).GetTotalNumHs() > 0


def card_id(prefix, smi):
    return prefix + hashlib.md5(smi.encode()).hexdigest()[:10]


# ---------------------------------------------------------------- molecule sources

SUBS = [("C", 0), ("CC", 0), ("CCC", 0), ("C(C)C", 0), ("C(C)(C)C", 0), ("C=C", 0), ("C#C", 0),
        ("O", 1), ("OC", 1), ("N", 1), ("Cl", 1), ("Br", 1), ("F", 1), ("I", 1), ("S", 1),
        ("C(=O)O", 0), ("C=O", 0), ("C(=O)C", 0), ("c1ccccc1", 0), ("CO", 0), ("C#N", 0),
        ("C(=O)OC", 0), ("CBr", 0), ("CCl", 0), ("C1CC1", 0), ("C(F)(F)F", 0), ("CC=C", 0),
        ("Cc1ccccc1", 0), ("CN", 0), ("CS", 0), ("CC(C)C", 0), ("C(=O)N", 0), ("CCO", 0)]


def random_center(n_subs, distinct=True, max_heavy=15):
    for _ in range(500):
        picks = rng.sample(SUBS, n_subs) if distinct else None
        if not distinct:
            a = rng.choice(SUBS); rest = rng.sample([s for s in SUBS if s != a], n_subs - 2)
            picks = [a, a] + rest; rng.shuffle(picks)
        het = sum(h for _, h in picks)
        if het > (1 if n_subs == 4 else 2):
            continue
        smi = "C" + "".join("(%s)" % s for s, _ in picks[:-1]) + picks[-1][0]
        m = Chem.MolFromSmiles(smi)
        if m is None or m.GetNumHeavyAtoms() > max_heavy:
            continue
        return m
    return None


RS_CURATED = [
    ("2-butanol", "CC(O)CC"), ("2-bromobutane", "CC(Br)CC"), ("2-chlorobutane", "CCC(C)Cl"),
    ("alanine", "CC(N)C(=O)O"), ("lactic acid", "CC(O)C(=O)O"), ("glyceraldehyde", "OCC(O)C=O"),
    ("3-methylhexane", "CCCC(C)CC"), ("1-phenylethanol", "CC(O)c1ccccc1"),
    ("1-phenylethylamine", "CC(N)c1ccccc1"), ("ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("naproxen", "COc1ccc2cc(ccc2c1)C(C)C(=O)O"), ("carvone", "CC1=CCC(CC1=O)C(=C)C"),
    ("limonene", "CC1=CCC(CC1)C(=C)C"), ("3-methylcyclohexanone", "CC1CCCC(=O)C1"),
    ("2-methylcyclohexanone", "CC1CCCCC1=O"), ("3-methylcyclohexene", "CC1CCCC=C1"),
    ("4-methylcyclohexene", "CC1CCC=CC1"), ("2-chlorobutanoic acid", "CCC(Cl)C(=O)O"),
    ("serine", "NC(CO)C(=O)O"), ("cysteine", "NC(CS)C(=O)O"),
    ("phenylalanine", "NC(Cc1ccccc1)C(=O)O"), ("valine", "CC(C)C(N)C(=O)O"),
    ("leucine", "CC(C)CC(N)C(=O)O"), ("1-bromo-1-chloroethane", "CC(Cl)Br"),
    ("bromochlorofluoromethane", "FC(Cl)Br"), ("3-buten-2-ol", "CC(O)C=C"),
    ("2-methylbutanal", "CCC(C)C=O"), ("epichlorohydrin", "ClCC1CO1"),
    ("propylene oxide", "CC1CO1"), ("sec-butylamine", "CCC(C)N"),
    ("nicotine", "CN1CCCC1c1cccnc1"), ("mandelic acid", "OC(C(=O)O)c1ccccc1"),
    ("citronellal", "CC(CCC=C(C)C)CC=O"), ("2-methyl-1-butanol", "CCC(C)CO"),
    ("2-pentanol", "CCCC(C)O"), ("3-hexanol", "CCCC(O)CC"), ("3-chloro-1-butene", "CC(Cl)C=C"),
    ("2-butanethiol", "CCC(C)S"), ("2-methoxybutane", "CCC(C)OC"),
    ("3-bromocyclohexene", "BrC1CCCC=C1"), ("2-hydroxybutanenitrile", "CCC(O)C#N"),
    ("ethosuximide", "CCC1(C)CC(=O)NC1=O"), ("thalidomide", "O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1"),
    ("1-chloro-1-phenylethane", "CC(Cl)c1ccccc1"), ("2-phenylbutane", "CCC(C)c1ccccc1"),
    ("3-methyl-1-pentyne", "CCC(C)C#C"), ("2-aminobutanoic acid", "CCC(N)C(=O)O"),
    ("2-chloropropanal", "CC(Cl)C=O"), ("2-methylbutanoic acid", "CCC(C)C(=O)O"),
]

# Curated molecules for the chirality deck (stereo written explicitly where it matters)
CH_CURATED = [
    ("3-pentanol", "CCC(O)CC"), ("2-propanol", "CC(C)O"), ("cyclohexanol", "OC1CCCCC1"),
    ("glycerol", "OCC(O)CO"), ("citric acid", "OC(=O)CC(O)(CC(=O)O)C(=O)O"),
    ("cis-4-methylcyclohexanol", "C[C@H]1CC[C@@H](O)CC1"),
    ("trans-4-methylcyclohexanol", "C[C@H]1CC[C@H](O)CC1"),
    ("meso-2,3-dibromobutane", "C[C@@H](Br)[C@H](Br)C"),
    ("(2R,3R)-2,3-dibromobutane", "C[C@@H](Br)[C@@H](Br)C"),
    ("meso-tartaric acid", "O=C(O)[C@H](O)[C@@H](O)C(=O)O"),
    ("(R,R)-tartaric acid", "O=C(O)[C@@H](O)[C@H](O)C(=O)O"),
    ("cis-1,2-dimethylcyclohexane", "C[C@H]1CCCC[C@H]1C"),
    ("trans-1,2-dimethylcyclohexane", "C[C@@H]1CCCC[C@H]1C"),
    ("cis-1,3-dimethylcyclohexane", "C[C@H]1CCC[C@@H](C)C1"),
    ("trans-1,3-dimethylcyclohexane", "C[C@H]1CCC[C@H](C)C1"),
    ("1,1-dimethylcyclohexane", "CC1(C)CCCCC1"), ("methylcyclohexane", "CC1CCCCC1"),
    ("2-methylpropanoic acid", "CC(C)C(=O)O"), ("3-methylpentane", "CCC(C)CC"),
    ("meso-2,4-pentanediol", "C[C@H](O)C[C@@H](C)O"), ("(2R,4R)-2,4-pentanediol", "C[C@@H](O)C[C@@H](C)O"),
    ("meso-hydrobenzoin", "O[C@H](c1ccccc1)[C@@H](O)c1ccccc1"),
    ("(R,R)-hydrobenzoin", "O[C@@H](c1ccccc1)[C@@H](O)c1ccccc1"),
    ("cis-cyclopentane-1,2-diol", "O[C@H]1CCC[C@H]1O"),
    ("trans-cyclopentane-1,2-diol", "O[C@@H]1CCC[C@H]1O"),
    ("menthol", "CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O"), ("threonine", "C[C@@H](O)[C@H](N)C(=O)O"),
    ("ephedrine", "CN[C@@H](C)[C@H](O)c1ccccc1"), ("glycine", "NCC(=O)O"),
    ("2-bromo-3-chlorobutane", "C[C@@H](Br)[C@H](Cl)C"),
    ("cis-1,2-dichlorocyclopropane", "Cl[C@H]1C[C@H]1Cl"),
    ("trans-1,2-dichlorocyclopropane", "Cl[C@@H]1C[C@H]1Cl"),
    ("cis-1,3-dibromocyclobutane", "Br[C@H]1C[C@@H](Br)C1"),
    ("2-methylcyclohexanol (trans)", "C[C@@H]1CCCC[C@H]1O"),
    ("1-methylcyclohexanol", "CC1(O)CCCCC1"), ("4-tert-butylcyclohexanone", "CC(C)(C)C1CCC(=O)CC1"),
    ("2,3-butanediol (meso)", "C[C@@H](O)[C@H](C)O"), ("2,3-butanediol (R,R)", "C[C@@H](O)[C@@H](C)O"),
    ("3-methylcyclohexanone", "C[C@@H]1CCCC(=O)C1"), ("4-methylcyclohexanone", "CC1CCC(=O)CC1"),
    ("2-methylcyclohexanone", "C[C@H]1CCCCC1=O"), ("cyclohexene", "C1CCC=CC1"),
    ("isoleucine", "CC[C@H](C)[C@H](N)C(=O)O"), ("camphor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"),
    ("ibuprofen", "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O"), ("isobutylbenzene", "CC(C)Cc1ccccc1"),
    ("2-methylbutane", "CCC(C)C"), ("3-ethylpentane", "CCC(CC)CC"), ("2-butanol", "CC[C@@H](C)O"),
    ("1,2-dibromoethane", "BrCCBr"), ("diethyl ether", "CCOCC"), ("cumene", "CC(C)c1ccccc1"),
]

RING_SUBS = ["C", "O", "Cl", "Br", "CC", "C(=O)O", "N", "F", "OC", "c1ccccc1", "C(C)C"]


def ring_mol(n, pos, xs):
    toks = []
    for i in range(n):
        t = "C1" if i in (0, n - 1) else "C"
        if n - 1 == 0:
            t = "C1"
        if i in pos:
            t += "(%s)" % xs[pos.index(i)]
        toks.append(t)
    return Chem.MolFromSmiles("".join(toks))


def random_tags(m, atoms):
    m = Chem.Mol(m)
    for a in atoms:
        m.GetAtomWithIdx(a).SetChiralTag(rng.choice([CW, CCW]))
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    return Chem.MolFromSmiles(Chem.MolToSmiles(m))


# ---------------------------------------------------------------- R/S deck

def rs_card(m, name=None, src="gen"):
    centers = potential_centers(m)
    if len(centers) != 1:
        return None
    c = centers[0]
    t = Chem.Mol(m)
    t.GetAtomWithIdx(c).SetChiralTag(rng.choice([CW, CCW]))
    t = Chem.MolFromSmiles(Chem.MolToSmiles(t))
    c = potential_centers(t)[0]
    explicit = rng.random() < 0.4 and t.GetAtomWithIdx(c).GetTotalNumHs() == 1
    drawn = depict(t, [c], explicit_h=[c] if explicit else ())
    if drawn is None:
        return None
    read = read_back(drawn)
    lab = cip_labels(read).get(c)
    if lab not in ("R", "S"):
        return None
    pri = neighbor_priorities(read, c)
    if pri is None:
        return None
    svg, coords = render(drawn)
    notes = []
    def clearance(pt):
        d = min(math.hypot(pt[0] - q[0], pt[1] - q[1]) for q in coords)
        for b in drawn.GetBonds():
            a1, a2 = coords[b.GetBeginAtomIdx()], coords[b.GetEndAtomIdx()]
            d = min(d, math.hypot(pt[0] - (a1[0] + a2[0]) / 2, pt[1] - (a1[1] + a2[1]) / 2))
        return d
    for n, p in pri.items():
        x0, y0 = coords[c]; x1, y1 = coords[n]
        L = math.hypot(x1 - x0, y1 - y0) or 1
        mx, my = x0 + 0.58 * (x1 - x0), y0 + 0.58 * (y1 - y0)
        px, py = -(y1 - y0) / L * 14, (x1 - x0) / L * 14
        pt = max([(mx + px, my + py), (mx - px, my - py)], key=clearance)
        notes.append({"x": round(pt[0], 1), "y": round(pt[1], 1), "t": str(p), "k": "p%d" % p})
    implicit_h = len(pri) == 3
    # where does priority #4 point, and which way does 1->2->3 run on screen?
    def bdir(n):
        b = drawn.GetBondBetweenAtoms(c, n)
        if b.GetBeginAtomIdx() != c:
            return None
        return {Chem.BondDir.BEGINWEDGE: "front", Chem.BondDir.BEGINDASH: "back"}.get(b.GetBondDir())
    if implicit_h:
        dirs = [bdir(n) for n in pri]
        h4 = "back" if "front" in dirs and "back" not in dirs else (
             "front" if "back" in dirs and "front" not in dirs else "plane")
    else:
        four = [n for n, p in pri.items() if p == 4][0]
        h4 = bdir(four) or "plane"
    p1, p2, p3 = (coords[[n for n, p in pri.items() if p == k][0]] for k in (1, 2, 3))
    cross = (p2[0] - p1[0]) * (p3[1] - p1[1]) - (p2[1] - p1[1]) * (p3[0] - p1[0])
    sense = "cw" if cross > 0 else "ccw"  # screen y points down
    if h4 in ("front", "back"):
        guess = "R" if (sense == "cw") == (h4 == "back") else "S"
        if guess != lab:
            h4 = "plane"  # unusual geometry: don't give the shortcut explanation
    smi = iso(t)
    return {"id": card_id("rs", smi + str(explicit)), "svg": svg, "a": lab, "name": name,
            "notes": notes, "hImp": implicit_h, "h4": h4, "sense": sense, "smi": smi}


def build_rs(target=300):
    cards, seen = [], set()
    def add(card):
        if card and card["smi"] not in seen:
            seen.add(card["smi"]); cards.append(card)
    for name, smi in RS_CURATED:
        m = Chem.MolFromSmiles(smi)
        for _ in range(6):  # try to get both enantiomers
            add(rs_card(m, name, "cur"))
    while len(cards) < target:
        m = random_center(3 if rng.random() < 0.8 else 4)
        if m:
            add(rs_card(m))
    rng.shuffle(cards)
    return cards[:target]


# ---------------------------------------------------------------- chirality deck

def ch_card(t, name=None):
    t = Chem.MolFromSmiles(Chem.MolToSmiles(t))
    chiral = is_chiral(t)
    if chiral is None:
        return None
    # atoms with specified stereo need wedges
    Chem.AssignStereochemistry(t, cleanIt=True, force=True)
    centers = [a.GetIdx() for a in t.GetAtoms() if a.GetChiralTag() in (CW, CCW)]
    unspecified = [a for a in potential_centers(t) if a not in centers]
    if unspecified:
        return None  # would be ambiguous
    fake = []
    if not centers and rng.random() < 0.55:
        # wedge a non-stereogenic sp3 carbon anyway so wedges never give the answer away
        opts = [a.GetIdx() for a in t.GetAtoms() if a.GetAtomicNum() == 6
                and a.GetHybridization() == Chem.HybridizationType.SP3 and a.GetDegree() >= 3]
        if opts:
            fake = [rng.choice(opts)]
    explicit = [c for c in centers if t.GetAtomWithIdx(c).GetTotalNumHs() == 1 and rng.random() < 0.2]
    drawn = depict(t, centers, explicit_h=explicit, fake=fake)
    if drawn is None:
        return None
    read = read_back(drawn)
    labs = cip_labels(read)
    svg, coords = render(drawn)
    notes = []
    for idx, lab in labs.items():
        if lab not in ("R", "S"):
            continue
        dx, dy = open_dir(drawn, coords, idx)
        notes.append({"x": round(coords[idx][0] + 22 * dx, 1), "y": round(coords[idx][1] + 22 * dy, 1),
                      "t": lab, "k": "lab"})
    nc = len([1 for l in labs.values() if l in ("R", "S")])
    if chiral:
        why = ("One chirality center (%s) → non-superimposable on its mirror image." % "/".join(sorted(set(labs.values())))
               if nc == 1 else "%d chirality centers and no internal mirror plane → chiral." % nc)
        kind = "one" if nc == 1 else "multi"
    elif nc == 0 and not centers:
        why = "No chirality centers: every sp³ carbon has two identical groups → achiral."
        kind = "none"
    elif nc >= 2:
        why = "Meso: has chirality centers, but an internal mirror plane makes it superimposable on its mirror image → achiral."
        kind = "meso"
    else:
        why = "Symmetric (cis/trans, not chirality centers) — it has a mirror plane → achiral."
        kind = "sym"
    smi = iso(t)
    return {"id": card_id("ch", smi), "svg": svg, "a": "Y" if chiral else "N", "name": name,
            "notes": notes, "why": why, "kind": kind, "smi": smi}


def gen_chirality_candidates():
    # 0-centre achiral, central carbon with two identical groups
    for _ in range(140):
        m = random_center(3 if rng.random() < 0.7 else 4, distinct=False)
        if m and not potential_centers(m):
            yield m, None
    # one-centre chiral
    for _ in range(90):
        m = random_center(3)
        if m:
            c = potential_centers(m)
            if len(c) == 1:
                yield random_tags(m, c), None
    # chains X-CH(Y)-[CH2]-CH(Y)-X  (meso or chiral) and unsymmetrical versions
    ends = ["C", "CC", "c1ccccc1", "C(=O)O", "CO", "C(C)C"]
    ys = ["O", "Cl", "Br", "N", "C", "OC", "F"]
    for _ in range(320):
        x = rng.choice(ends); y = rng.choice(ys)
        if rng.random() < 0.25:
            x2, y2 = rng.choice(ends), rng.choice(ys)
        else:
            x2, y2 = x, y
        if x == y or x2 == y2:
            continue
        spacer = rng.choice(["", "", "C"])
        left = {"CO": "OC", "C(=O)O": "OC(=O)", "C(C)C": "CC(C)"}.get(x, x)
        smi = "%sC(%s)%sC(%s)%s" % (left, y, spacer, y2, x2)
        m = Chem.MolFromSmiles(smi)
        if m is None or m.GetNumHeavyAtoms() > 18:
            continue
        c = potential_centers(m)
        if len(c) == 2:
            yield random_tags(m, c), None
    # rings
    for _ in range(420):
        n = rng.choice([3, 4, 5, 5, 6, 6, 6])
        opts = [(0, 1)] + ([(0, 2)] if n >= 4 else []) + ([(0, 3)] if n == 6 else [])
        pos = list(rng.choice(opts))
        a = rng.choice(RING_SUBS)
        b = a if rng.random() < 0.7 else rng.choice(RING_SUBS)
        m = ring_mol(n, pos, [a, b])
        if m is None:
            continue
        c = potential_centers(m)
        if c:
            yield random_tags(m, c), None


def build_chirality(target=300):
    buckets = {"none": [], "meso": [], "sym": [], "one": [], "multi": []}
    seen = set()
    def add(card):
        if card and card["smi"] not in seen:
            seen.add(card["smi"]); buckets[card["kind"]].append(card)
    for name, smi in CH_CURATED:
        add(ch_card(Chem.MolFromSmiles(smi), name))
    for m, name in gen_chirality_candidates():
        add(ch_card(m, name))
    for k, v in buckets.items():
        print("  chirality bucket", k, len(v))
    half = target // 2
    def take(lst, n):
        named = [c for c in lst if c["name"]]
        rest = [c for c in lst if not c["name"]]
        rng.shuffle(rest)
        return (named + rest)[:n]
    achiral_pool = take(buckets["meso"], 70) + take(buckets["sym"], 25)
    achiral = achiral_pool + take(buckets["none"], half - len(achiral_pool))
    chiral = take(buckets["one"], 60)
    chiral += take(buckets["multi"], half - len(chiral))
    cards = achiral + chiral
    rng.shuffle(cards)
    return cards


if __name__ == "__main__":
    import os
    here = os.path.dirname(os.path.abspath(__file__))
    rs = build_rs()
    print("R/S cards:", len(rs), " R:", sum(c["a"] == "R" for c in rs))
    ch = build_chirality()
    print("chirality cards:", len(ch), " chiral:", sum(c["a"] == "Y" for c in ch))
    for c in rs + ch:
        c.pop("smi", None)
    out = os.path.join(here, "..", "app")
    with open(os.path.join(out, "data.js"), "w") as f:
        f.write("// generated by tools/generate.py\nwindow.DECKS=")
        json.dump({"rs": rs, "chiral": ch}, f, separators=(",", ":"), ensure_ascii=False)
        f.write(";\n")
    with open(os.path.join(out, "mol.css"), "w") as f:
        for s, cls in STYLE_MAP.items():
            f.write(".mol .%s{%s}\n" % (cls, s))
    print("styles:", len(STYLE_MAP), " data.js bytes:", os.path.getsize(os.path.join(out, "data.js")))
