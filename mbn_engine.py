"""
mbn_engine.py — Faithful Python port of MBN_ChargeFlow_Stoich_Master (v2, 2026-12-25)

Pure-stdlib port of the embedded JavaScript engine:
  * MathisQ charge equations   (EQ-4 N-Emission, EQ-5 S-Intake, EQ-7 Eq-Net,
                                EQ-8 Recycled, EQ-9 Through, EQ-10 R-eff, EQ-11 omega)
  * generateElements()         (Mathis 19-Slot Periodic Table, Z=1..98, with the
                                Carbon and Oxygen layout overrides)
  * analyzeMBN / findBestBond  (MBN bonding rules: N>S through-charge 100/75,
                                polar repulsion 0, carousel interlock 65/45)
  * parseFormula / formulaFromAtoms / fuzzySearch
  * STOICH                     (Charge-Flow Stoichiometry Engine: R1 closure,
                                R2 stack conservation via exact rational solver,
                                R3 channel mating, R4 charge-flow closure)
  * IONIC                      (Traditional ionic-bond audit: oxidation-state
                                rules, cost-ranked DFS, Pauling % ionic character)
  * validateLayoutAtoms        (MBN layout checker + score)
  * runNMR / drawNMR data      (Charge-NMR peak computation)
  * placement                  (findOpenSpot / relaxOverlaps / atomClearance)
  * exportToCypher             (graph export string, byte-identical format)

Every constant and branch mirrors the source JS 1:1. Source of truth:
    MBN_ChargeFlow_Stoich_Master_20261225_v2.txt  (embedded <script> block)
"""
from __future__ import annotations
import json
import math
import os
import random
import re
from fractions import Fraction
from typing import Dict, List, Optional, Set, Tuple

# ----------------------------------------------------------------------------
# Element tables (verbatim from the source file)
# ----------------------------------------------------------------------------
ATOMIC_WEIGHTS = [0,1.008,4.003,6.941,9.012,10.81,12.011,14.007,15.999,18.998,20.180,22.990,24.305,26.982,28.086,30.974,32.065,35.453,39.948,39.098,40.078,44.956,47.867,50.942,51.996,54.938,55.845,58.933,58.693,63.546,65.38,69.723,72.630,74.922,78.971,79.904,83.798,85.468,87.62,88.906,91.224,92.906,95.95,98,101.07,102.906,106.42,107.868,112.414,114.818,118.710,121.760,127.60,126.904,131.293,132.905,137.327,138.905,140.116,140.908,144.242,145,150.36,151.964,157.25,158.925,162.500,164.930,167.259,168.934,173.045,174.967,178.49,180.948,183.84,186.207,190.23,192.217,195.084,196.967,200.592,204.38,207.2,208.980,209,210,222,223,226,227,232.038,231.036,238.029,237,244,243,247,247,251]

ATOMIC_FORMS = [0,'gas','gas','solid','solid','solid','solid','gas','gas','gas','gas','solid','solid','solid','solid','solid','solid','gas','gas','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','liquid','gas','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','gas','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','liquid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid','solid']

ATOMIC_CATS = [0,'Nonmetal','Noble Gas','Alkali Metal','Alkaline Earth','Metalloid','Nonmetal','Nonmetal','Nonmetal','Halogen','Noble Gas','Alkali Metal','Alkaline Earth','Post-Transition','Metalloid','Nonmetal','Nonmetal','Halogen','Noble Gas','Alkali Metal','Alkaline Earth','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Post-Transition','Metalloid','Metalloid','Nonmetal','Halogen','Noble Gas','Alkali Metal','Alkaline Earth','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Post-Transition','Post-Transition','Metalloid','Metalloid','Halogen','Noble Gas','Alkali Metal','Alkaline Earth','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Lanthanide','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Transition','Post-Transition','Post-Transition','Post-Transition','Post-Transition','Metalloid','Halogen','Noble Gas','Alkali Metal','Alkaline Earth','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide','Actinide']

ATOMIC_NAMES = {1:'Hydrogen',2:'Helium',3:'Lithium',4:'Beryllium',5:'Boron',6:'Carbon',7:'Nitrogen',8:'Oxygen',9:'Fluorine',10:'Neon',11:'Sodium',12:'Magnesium',13:'Aluminum',14:'Silicon',15:'Phosphorus',16:'Sulfur',17:'Chlorine',18:'Argon',19:'Potassium',20:'Calcium',21:'Scandium',22:'Titanium',23:'Vanadium',24:'Chromium',25:'Manganese',26:'Iron',27:'Cobalt',28:'Nickel',29:'Copper',30:'Zinc',31:'Gallium',32:'Germanium',33:'Arsenic',34:'Selenium',35:'Bromine',36:'Krypton',37:'Rubidium',38:'Strontium',39:'Yttrium',40:'Zirconium',41:'Niobium',42:'Molybdenum',43:'Technetium',44:'Ruthenium',45:'Rhodium',46:'Palladium',47:'Silver',48:'Cadmium',49:'Indium',50:'Tin',51:'Antimony',52:'Tellurium',53:'Iodine',54:'Xenon',55:'Cesium',56:'Barium',57:'Lanthanum',58:'Cerium',59:'Praseodymium',60:'Neodymium',61:'Promethium',62:'Samarium',63:'Europium',64:'Gadolinium',65:'Terbium',66:'Dysprosium',67:'Holmium',68:'Erbium',69:'Thulium',70:'Ytterbium',71:'Lutetium',72:'Hafnium',73:'Tantalum',74:'Tungsten',75:'Rhenium',76:'Osmium',77:'Iridium',78:'Platinum',79:'Gold',80:'Mercury',81:'Thallium',82:'Lead',83:'Bismuth',84:'Polonium',85:'Astatine',86:'Radon',87:'Francium',88:'Radium',89:'Actinium',90:'Thorium',91:'Protactinium',92:'Uranium',93:'Neptunium',94:'Plutonium',95:'Americium',96:'Curium',97:'Berkelium',98:'Californium'}

SOURCE_URL = "https://milesmathis.forumotion.com/t895-claude-tackles-the-atomic-structure-question-for-phase-2-abridged-chat-log"

# ----------------------------------------------------------------------------
# Visual config (CFG in the source; hex colors kept as ints for plotly mapping)
# ----------------------------------------------------------------------------
CFG = {
    'Proton':   {'radius': 1.0, 'color': 0xf00202},
    'Neutron':  {'radius': 1.0, 'color': 0x02f002},
    'Electron': {'radius': 0.1, 'color': 0xf0f002},
    'Stack':    {'scaleFactor': 1.1, 'Colors': [0x000000, 0xa0a0a0, 0x0f0ff4, 0xff00ff, 0xf01d17, 0x0ff00f, 0x00ffff]},
    'Charge':   {'scaleFactor': 7.0, 'maxOpacity': 0.4},
    'Segments': 16,
    'CarouselRadius': 6.0,
    'PillarOffset': 5.0,
    'CapOffset': 8.5,
    'ParticleSize': 0.35,
}

DIR_VECTORS = {'N': (0, 1, 0), 'S': (0, -1, 0), 'E': (1, 0, 0),
               'W': (-1, 0, 0), 'F': (0, 0, 1), 'B': (0, 0, -1)}

# ----------------------------------------------------------------------------
# MathisQ — charge equations
# ----------------------------------------------------------------------------
class MathisQEngine:
    SOURCE_URL = SOURCE_URL
    SPIN_CW, SPIN_CCW = 1.0, 0.5
    CAP_BLOCK = 0.0
    HOOK_OUT, HOOK_IN, HOOK_NONE = 1.0, 0.3, 0.0
    ATTEN = 0.05
    ETA_RECYCLE, ETA_THROUGH = 0.80, 0.80  # NOTE: source has ETA_RECYCLE=0.65
    ETA_RECYCLE = 0.65
    KAPPA_EQ = 0.20
    MAX_SLOT = 6
    CAP_EM, CAP_IN = 0.20, 0.20
    CAR_INTAKE_EVEN = 0.10
    CAR_R, PROT_R, PILLAR_SC = 6.0, 1.0, 1.1

    @classmethod
    def spin_factor(cls, n: int) -> float:
        return cls.SPIN_CW if n % 2 == 1 else cls.SPIN_CCW

    @classmethod
    def hook_factor(cls, h: str) -> float:
        return cls.HOOK_OUT if h == 'OUT' else cls.HOOK_IN if h == 'IN' else cls.HOOK_NONE

    @classmethod
    def cap_factor(cls, sealed: bool) -> float:
        return cls.CAP_BLOCK if sealed else 1.0

    @classmethod
    def carousel_emission(cls, arr, spin_dir: str, hook_state: str) -> float:
        n = len(arr)
        if not n:
            return 0.0
        spin = cls.SPIN_CW if spin_dir == '+' else cls.SPIN_CCW
        return min(1.0, (n / cls.MAX_SLOT) * spin * cls.hook_factor(hook_state))

    @classmethod
    def equatorial_net(cls, slots, dirs) -> float:
        return (cls.carousel_emission(slots['ce'], dirs['E']['spin'], dirs['E']['hook']) +
                cls.carousel_emission(slots['cw'], dirs['W']['spin'], dirs['W']['hook']) +
                cls.carousel_emission(slots['cf'], dirs['F']['spin'], dirs['F']['hook']) +
                cls.carousel_emission(slots['cb'], dirs['B']['spin'], dirs['B']['hook']))

    @classmethod
    def charge_recycling(cls, slots) -> float:
        s = 0.0
        for cars_i in (slots['ce'], slots['cw'], slots['cf'], slots['cb']):
            n = len(cars_i)
            if n > 0 and n % 2 == 0:
                s += n * cls.CAR_INTAKE_EVEN
        return min(1.0, s * cls.ETA_RECYCLE)

    @classmethod
    def north_emission(cls, slots, dirs) -> float:
        f_spin = cls.spin_factor(len(slots['pn']))
        f_cap = cls.cap_factor(dirs['N']['capSeal'])
        return min(1.0, (len(slots['pn']) / cls.MAX_SLOT) * f_spin * f_cap
                   + len(slots['capN']) * cls.CAP_EM
                   + cls.KAPPA_EQ * cls.equatorial_net(slots, dirs))

    @classmethod
    def south_intake(cls, slots, dirs) -> float:
        f_spin = cls.spin_factor(len(slots['ps']))
        f_cap = cls.cap_factor(dirs['S']['capSeal'])
        return min(1.0, (len(slots['ps']) / cls.MAX_SLOT) * f_spin * f_cap
                   + len(slots['capS']) * cls.CAP_IN
                   + cls.ETA_RECYCLE * cls.charge_recycling(slots) * 0.3)

    @classmethod
    def through_charge(cls, slots, dirs) -> float:
        return cls.south_intake(slots, dirs) * cls.ETA_THROUGH

    @classmethod
    def effective_radius(cls, slots) -> float:
        core_r = cls.PROT_R * (max(1, len(slots['core'])) ** (1.0/3.0)) * cls.PILLAR_SC
        max_car = max(0, len(slots['ce']), len(slots['cw']), len(slots['cf']), len(slots['cb']))
        if max_car > 0:
            core_r += cls.PROT_R * max_car * 0.5 + cls.CAR_R
        return core_r

    @classmethod
    def carousel_ang_vel(cls, slots, dirs) -> float:
        p_t = cls.through_charge(slots, dirs)
        t_c = len(slots['ce']) + len(slots['cw']) + len(slots['cf']) + len(slots['cb'])
        return p_t / max(1, t_c * cls.CAR_R * cls.CAR_R) * 50 if t_c else 0.0

    @classmethod
    def equatorial_pressure(cls, arr, spin_dir: str, hook_state: str, phi_through: float) -> float:
        return cls.carousel_emission(arr, spin_dir, hook_state) * (1 + phi_through) / max(1, len(arr) * 2)

    @classmethod
    def calculate_ie1(cls, slots, dirs, occupied_dirs=None) -> float:
        recyc = cls.charge_recycling(slots)
        eq_net = cls.equatorial_net(slots, dirs)
        thru_ch = cls.through_charge(slots, dirs)
        n_em = cls.north_emission(slots, dirs)
        eff_r = cls.effective_radius(slots)
        if occupied_dirs:
            if 'N' in occupied_dirs:
                n_em *= 0.4
            if 'S' in occupied_dirs:
                thru_ch *= 0.4
        ie1 = (recyc * 250 + eq_net * 80) - (thru_ch * 100 + n_em * 300) - (eff_r * 4) + 60
        return max(2.0, ie1)

    @classmethod
    def bond_strength(cls, sA: dict, sB: dict) -> int:
        emA, emB = sA.get('em') or 0.0, sB.get('em') or 0.0
        inA, inB = sA.get('intake') or 0.0, sB.get('intake') or 0.0
        isA_N, isA_S = emA > 0.2, inA > 0.2
        isB_N, isB_S = emB > 0.2, inB > 0.2
        if (isA_N and isB_S) or (isA_S and isB_N):
            if (sA['hook'] == 'OUT' and sB['hook'] == 'IN') or (sA['hook'] == 'IN' and sB['hook'] == 'OUT'):
                return 100
            return 75
        if (isA_N and isB_N) or (isA_S and isB_S):
            return 0
        if sA['spin'] != sB['spin']:
            return 65 if (sA['hook'] == 'OUT' and sB['hook'] == 'OUT') else 45
        return 0

    @classmethod
    def layout_score(cls, bonds, n_atoms: int) -> int:
        total = sum(b['strength'] for b in bonds)
        return min(100, round(total / max(1, n_atoms * 50) * 100))

    @classmethod
    def compute_profile(cls, slots, dirs) -> dict:
        """Mirrors MathisQ.computeProfile — fills em/intake on the direction dicts."""
        p = {}
        p['N'] = {'size': len(slots['pn']), 'spin': dirs['N']['spin'], 'hook': dirs['N']['hook'],
                  'capSeal': dirs['N']['capSeal'], 'em': cls.north_emission(slots, dirs), 'intake': 0.05}
        p['S'] = {'size': len(slots['ps']), 'spin': dirs['S']['spin'], 'hook': dirs['S']['hook'],
                  'capSeal': dirs['S']['capSeal'], 'em': 0.05, 'intake': cls.south_intake(slots, dirs)}
        key_map = {'E': 'ce', 'W': 'cw', 'F': 'cf', 'B': 'cb'}
        for d in ('E', 'W', 'F', 'B'):
            arr, dv = slots[key_map[d]], dirs[d]
            em = cls.carousel_emission(arr, dv['spin'], dv['hook'])
            p[d] = {'size': len(arr), 'spin': dv['spin'], 'hook': dv['hook'], 'capSeal': dv['capSeal'],
                    'em': em,
                    'intake': min(0.8, 0.2 + len(arr) * 0.05) if (len(arr) > 0 and len(arr) % 2 == 0) else 0.05}
        return p

MQ = MathisQEngine

# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def slot_count(v) -> int:
    return len(v) if isinstance(v, list) else (v or 0)

def get_slot_color(sz: int) -> int:
    colors = CFG['Stack']['Colors']
    if sz <= 0:
        return colors[0]
    if sz >= len(colors):
        return colors[-1]
    return colors[sz]

def hook_state_fn(arr) -> str:
    return 'none' if len(arr) == 0 else ('OUT' if len(arr) % 2 == 1 else 'IN')

def format_charge_flow_strength(s) -> str:
    return f"{s}/100"

# ----------------------------------------------------------------------------
# generateElements — verbatim port including the Z=6 / Z=8 overrides
# ----------------------------------------------------------------------------
def generate_elements() -> Dict[int, dict]:
    seq = [
        (1,'core','H'),(2,'core','He'),(3,'core','Li'),(4,'core','Be'),(5,'core','B'),
        (6,'pn','C'),(7,'ce','N'),(8,'cw','O'),(9,'cf','F'),(10,'cb','Ne'),
        (11,'pn','Na'),(12,'ps','Mg'),(13,'ce','Al'),(14,'cw','Si'),(15,'cf','P'),
        (16,'cb','S'),(17,'capS','Cl'),(18,'capN','Ar'),(19,'ctr','K'),(20,'ctr','Ca'),
        (21,'ce','Sc'),(22,'cw','Ti'),(23,'cf','V'),(24,'cb','Cr'),(25,'ce','Mn'),
        (26,'cw','Fe'),(27,'cf','Co'),(28,'cb','Ni'),(29,'ctr','Cu'),(30,'ctr','Zn'),
        (31,'pn','Ga'),(32,'ps','Ge'),(33,'capS','As'),(34,'capN','Se'),(35,'capS','Br'),
        (36,'capN','Kr'),(37,'core','Rb'),(38,'core','Sr'),(39,'ce','Y'),(40,'cw','Zr'),
        (41,'cf','Nb'),(42,'cb','Mo'),(43,'ce','Tc'),(44,'cw','Ru'),(45,'cf','Rh'),
        (46,'cb','Pd'),(47,'ctr','Ag'),(48,'ctr','Cd'),(49,'pn','In'),(50,'ps','Sn'),
        (51,'capS','Sb'),(52,'capN','Te'),(53,'capS','I'),(54,'capN','Xe'),
        (55,'core','Cs'),(56,'core','Ba'),(57,'ce','La'),(58,'cw','Ce'),(59,'cf','Pr'),
        (60,'cb','Nd'),(61,'ce','Pm'),(62,'cw','Sm'),(63,'cf','Eu'),(64,'cb','Gd'),
        (65,'pn','Tb'),(66,'ps','Dy'),(67,'capS','Ho'),(68,'capN','Er'),(69,'capS','Tm'),
        (70,'capN','Yb'),(71,'ce','Lu'),(72,'cw','Hf'),(73,'cf','Ta'),(74,'cb','W'),
        (75,'ce','Re'),(76,'cw','Os'),(77,'cf','Ir'),(78,'cb','Pt'),(79,'ctr','Au'),
        (80,'ctr','Hg'),(81,'pn','Tl'),(82,'ps','Pb'),(83,'capS','Bi'),(84,'capN','Po'),
        (85,'capS','At'),(86,'capN','Rn'),(87,'core','Fr'),(88,'core','Ra'),
        (89,'ce','Ac'),(90,'cw','Th'),(91,'cf','Pa'),(92,'cb','U'),(93,'ce','Np'),
        (94,'cw','Pu'),(95,'cf','Am'),(96,'cb','Cm'),(97,'ctr','Bk'),(98,'ctr','Cf'),
    ]
    sl = {'core': [], 'pn': [], 'ps': [], 'ce': [], 'cw': [], 'cf': [], 'cb': [],
          'capN': [], 'capS': [], 'ctr': []}
    elements: Dict[int, dict] = {}
    for z, add, name in seq:
        sl[add].append(1)
        if z == 6:  # Mathis Layout Override for Carbon
            sl = {'core': [1,1,1,1], 'pn': [1], 'ps': [1], 'ce': [], 'cw': [],
                  'cf': [], 'cb': [], 'capN': [], 'capS': [], 'ctr': []}
        if z == 8:  # Mathis Layout Override for Oxygen
            sl = {'core': [1,1,1,1,1,1], 'pn': [1], 'ps': [1], 'ce': [], 'cw': [],
                  'cf': [], 'cb': [], 'capN': [], 'capS': [], 'ctr': []}
        es = {k: list(v) for k, v in sl.items()}
        dr = {
            'N': {'size': len(es['pn']),  'spin': '+' if len(es['pn']) % 2 != 0 else '-',
                  'hook': 'OUT' if len(es['pn']) > 0 else 'none', 'capSeal': len(es['capN']) > 0},
            'S': {'size': len(es['ps']),  'spin': '+' if len(es['ps']) % 2 != 0 else '-',
                  'hook': 'IN' if len(es['ps']) > 0 else 'none', 'capSeal': len(es['capS']) > 0},
            'E': {'size': len(es['ce']),  'spin': '+' if len(es['ce']) % 2 != 0 else '-',
                  'hook': hook_state_fn(es['ce']), 'capSeal': False},
            'W': {'size': len(es['cw']),  'spin': '+' if len(es['cw']) % 2 != 0 else '-',
                  'hook': hook_state_fn(es['cw']), 'capSeal': False},
            'F': {'size': len(es['cf']),  'spin': '+' if len(es['cf']) % 2 != 0 else '-',
                  'hook': hook_state_fn(es['cf']), 'capSeal': False},
            'B': {'size': len(es['cb']),  'spin': '+' if len(es['cb']) % 2 != 0 else '-',
                  'hook': hook_state_fn(es['cb']), 'capSeal': False},
        }
        dirs = MQ.compute_profile(es, dr)
        ch = {'nEm': dirs['N']['em'], 'sIn': dirs['S']['intake'],
              'eEm': dirs['E']['em'], 'wEm': dirs['W']['em'],
              'fEm': dirs['F']['em'], 'bEm': dirs['B']['em']}
        elements[z] = {
            'name': name, 'slots': es, 'charge': ch, 'dirs': dirs,
            'thruCh': MQ.through_charge(es, dirs),
            'eqNet': MQ.equatorial_net(es, dr),
            'recyc': MQ.charge_recycling(es),
            'angV': MQ.carousel_ang_vel(es, dirs),
            'effR': MQ.effective_radius(es),
            'desc': f'{name} (Z={z})',
        }
    return elements

ELEMENTS = generate_elements()
SYMBOL_TO_Z = {ELEMENTS[zi]['name']: zi for zi in range(1, 99) if zi in ELEMENTS}

# ----------------------------------------------------------------------------
# MBN bonding
# ----------------------------------------------------------------------------
def analyze_mbn(zA: int, zB: int) -> List[dict]:
    atomA, atomB = ELEMENTS.get(zA), ELEMENTS.get(zB)
    if not atomA or not atomB:
        return []
    dir_order = ['N', 'S', 'E', 'W', 'F', 'B']
    results = []
    for dirA in dir_order:
        slotA = atomA['dirs'].get(dirA)
        if not slotA:
            continue
        for dirB in dir_order:
            slotB = atomB['dirs'].get(dirB)
            if not slotB:
                continue
            strength = MQ.bond_strength(slotA, slotB)
            results.append({
                'dirA': dirA, 'dirB': dirB, 'slotA': slotA, 'slotB': slotB,
                'bondType': 'MBN',
                'bondStatus': 'valid' if strength >= 70 else 'weak' if strength >= 40
                              else 'slip' if strength >= 20 else 'invalid',
                'prefix': '', 'strength': strength, 'mbnStr': f'{dirA}>{dirB}',
            })
    return results

def find_best_bond(zA: int, zB: int, occupiedA=None, occupiedB=None) -> Optional[dict]:
    blockedA = set(occupiedA or [])
    blockedB = set(occupiedB or [])
    candidates = [c for c in analyze_mbn(zA, zB)
                  if c['dirA'] not in blockedA and c['dirB'] not in blockedB]
    if not candidates:
        return None
    def status_rank(s):
        return {'valid': 3, 'weak': 2, 'slip': 1}.get(s, 0)
    candidates.sort(key=lambda c: (c['strength'], status_rank(c['bondStatus'])), reverse=True)
    return candidates[0]

def mbn_bond_string(zA: int, zB: int, bond: dict) -> str:
    ha = '/' + bond['slotA']['hook'] if bond['slotA']['hook'] != 'none' else ''
    hb = '/' + bond['slotB']['hook'] if bond['slotB']['hook'] != 'none' else ''
    sA, sB = bond['slotA'], bond['slotB']
    return (f"{ELEMENTS[zA]['name']} {bond['prefix']}[{bond['dirA']}:{sA['size']}/{sA['spin']}{ha}]"
            f">[{bond['dirB']}:{sB['size']}/{sB['spin']}{hb}] {ELEMENTS[zB]['name']}")

# ----------------------------------------------------------------------------
# Formula parsing / fuzzy search
# ----------------------------------------------------------------------------
_FORMULA_RE = re.compile(r'([A-Z][a-z]*)(\d*)')

def parse_formula(f: str) -> List[dict]:
    a = []
    for m in _FORMULA_RE.finditer(f):
        s, c = m.group(1), m.group(2)
        cnt = int(c) if c else 1
        z = SYMBOL_TO_Z.get(s)
        if z:
            for _ in range(cnt):
                a.append({'z': z, 'label': s})
    return a

def formula_from_atoms(atoms: List[dict]) -> str:
    counts, order = {}, []
    for a in atoms:
        sym = ELEMENTS[a['z']]['name'] if a['z'] in ELEMENTS else None
        if not sym:
            continue
        if sym not in counts:
            counts[sym] = 0
            order.append(sym)
        counts[sym] += 1
    return ''.join(sym + (str(counts[sym]) if counts[sym] > 1 else '') for sym in order)

def fuzzy_search(query: str, lst: List[str]) -> List[str]:
    query = query.lower().strip()
    if not query:
        return lst[:80]
    scored = []
    for item in lst:
        lower = item.lower()
        score = 100 if query in lower else sum(2 for c in lower if c in query)
        scored.append((item, score))
    scored = [x for x in scored if x[1] > 10]
    scored.sort(key=lambda x: x[1], reverse=True)
    return [x[0] for x in scored[:120]]

def load_molecule_library(path: Optional[str] = None) -> List[str]:
    """Load MBN_LIB_RAW (12,500 formulas). Prefers a bundled .txt sidecar,
    falls back to the curated preset list."""
    candidates = [
        path,
        os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mbn_library.txt'),
        os.path.join(os.getcwd(), 'mbn_library.txt'),
    ]
    for p in candidates:
        if p and os.path.exists(p):
            with open(p, 'r', encoding='utf-8', errors='replace') as fh:
                return [x.strip() for x in fh.read().split(',') if x.strip()]
    return ['H2O','NaCl','CO2','CH4','NH3','SF6','BaTiO3','LiF','C6H12O6','C2H5OH']

# ----------------------------------------------------------------------------
# STOICH — Charge-Flow Stoichiometry Engine (exact rational solver)
# ----------------------------------------------------------------------------
DIATOMIC = {'H': 1, 'N': 1, 'O': 1, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1}
NOBLE = {'He': 1, 'Ne': 1, 'Ar': 1, 'Kr': 1, 'Xe': 1, 'Rn': 1}

def _expand_term(term: str) -> Dict[str, int]:
    comp, matched = {}, ''
    for m in re.finditer(r'([A-Z][a-z]?)(\d*)', term):
        s, c = m.group(1), m.group(2)
        cnt = int(c, 10) if c else 1
        if s not in SYMBOL_TO_Z:
            raise ValueError(f'Unknown element "{s}" — the engine covers Z 1-98')
        comp[s] = comp.get(s, 0) + cnt
        matched += m.group(0)
    if not matched:
        raise ValueError(f'Cannot parse "{term}"')
    leftover = re.sub(r'[A-Z][a-z]?\d*', '', term)
    if leftover.replace(' ', ''):
        raise ValueError(f'Unparsed characters in "{term}" (formulas only, e.g. NaCl)')
    return comp

def _strip_coef(term: str):
    m = re.match(r'^(\d+)\s*(.*)$', term)
    return (int(m.group(1)), m.group(2)) if m else (1, term)

def _solve_matrix(matrix: List[List[int]]) -> Optional[List[int]]:
    """Minimal positive integer nullspace vector via exact Fraction Gauss-Jordan."""
    rows, cols = len(matrix), len(matrix[0])
    r = 0
    m = [[Fraction(v) for v in row] for row in matrix]
    pivot_map = []
    for c in range(cols):
        if r >= rows:
            break
        p = -1
        for i in range(r, rows):
            if m[i][c] != 0:
                p = i
                break
        if p < 0:
            continue
        m[r], m[p] = m[p], m[r]
        lead = m[r][c]
        for j in range(cols):
            m[r][j] /= lead
        for i in range(rows):
            if i == r or m[i][c] == 0:
                continue
            f = m[i][c]
            for j in range(cols):
                m[i][j] -= f * m[r][j]
        pivot_map.append((c, r))
        r += 1
    is_pivot = {pv[0] for pv in pivot_map}
    free_cols = [c for c in range(cols) if c not in is_pivot]
    if not free_cols:
        return None

    def evaluate(free_vals):
        x = [Fraction(0)] * cols
        for fc, v in free_vals.items():
            x[fc] = Fraction(v)
        for col, row in pivot_map:
            acc = Fraction(0)
            for fc, v in free_vals.items():
                if v:
                    acc -= m[row][fc] * Fraction(v)
            x[col] = acc
        if not any(v > 0 for v in x) or any(v < 0 for v in x):
            return None
        denom = 1
        for v in x:
            denom = denom * v.denominator // math.gcd(denom, v.denominator)
        ints = [v.numerator * denom // v.denominator for v in x]
        g = 0
        for v in ints:
            g = math.gcd(g, abs(v))
        if not g:
            return None
        scaled = [v // g for v in ints]
        if any(v <= 0 for v in scaled):
            return None
        return scaled

    if len(free_cols) == 1:
        fc = free_cols[0]
        denom = 1
        for col, row in pivot_map:
            denom = denom * m[row][fc].denominator // math.gcd(denom, m[row][fc].denominator)
        res = evaluate({fc: max(1, denom)})
        if not res:
            for t in range(1, 25):
                res = evaluate({fc: t})
                if res:
                    break
        return res
    a, b = free_cols[0], free_cols[1]
    for va in range(1, 7):
        for vb in range(1, 7):
            res = evaluate({a: va, b: vb})
            if res:
                return res
    return None

def channel_profile(z: int) -> dict:
    el = ELEMENTS[z]
    out, inn = [], []
    for d in ('N', 'S', 'E', 'W', 'F', 'B'):
        dd = el['dirs'].get(d)
        if not dd or dd['size'] == 0 or dd['hook'] == 'none' or dd['capSeal']:
            continue
        (out if dd['hook'] == 'OUT' else inn).append(d)
    is_noble = el['name'] in NOBLE
    weak = (len(out) + len(inn) == 0) and not is_noble
    return {'z': z, 'sym': el['name'], 'outDirs': out, 'inDirs': inn,
            'capacity': len(out) + len(inn) + (1 if weak else 0),
            'weak': weak, 'noble': is_noble,
            'nEm': el['charge']['nEm'], 'sIn': el['charge']['sIn'],
            'thruCh': el['thruCh'], 'eqNet': el['eqNet'], 'recyc': el['recyc'],
            'slots': el['slots']}

def stack_breakdown(z: int) -> str:
    s = ELEMENTS[z]['slots']
    parts = []
    for label, key in [('Core','core'),('PN','pn'),('PS','ps'),('CE','ce'),('CW','cw'),
                       ('CF','cf'),('CB','cb'),('CapN','capN'),('CapS','capS'),('Ctr','ctr')]:
        n = slot_count(s[key])
        if n > 0:
            parts.append(f'{label}{n}')
    return '\u00b7'.join(parts)

def mate_species(comp: Dict[str, int]) -> dict:
    """Mirrors buildMolecule's bonding loop without any 3D — the formula-level
    channel network. Returns atoms, occupied dirs, bonds, per-atom IE1, load."""
    atoms = []
    for sym in comp:
        atoms.extend([SYMBOL_TO_Z[sym]] * comp[sym])
    occ = [set() for _ in atoms]
    bonds = []
    for i in range(1, len(atoms)):
        best, best_j = None, -1
        for j in range(i):
            bd = find_best_bond(atoms[j], atoms[i], occ[j], occ[i])
            if bd and bd['bondStatus'] != 'invalid' and (not best or bd['strength'] > best['strength']):
                best, best_j = bd, j
        if best:
            bonds.append({'a': best_j, 'b': i, 'bond': best})
            occ[best_j].add(best['dirA'])
            occ[i].add(best['dirB'])
    ie1 = [MQ.calculate_ie1(ELEMENTS[z]['slots'], ELEMENTS[z]['dirs'], occ[idx])
           for idx, z in enumerate(atoms)]
    load = sum(b['bond']['strength'] / 100 for b in bonds)
    return {'atoms': atoms, 'occ': occ, 'bonds': bonds, 'ie1': ie1, 'load': load}

def stoich_compute(input_str: str) -> dict:
    """R1-R4 charge-flow balance. Returns a result dict (renderable by mbn_3d)."""
    steps = []
    norm = re.sub(r'\u2192|=>|=', '->', input_str)
    sides = [s.strip() for s in norm.split('->')]
    if len(sides) != 2 or not sides[0] or not sides[1]:
        return {'error': 'Write one arrow, e.g.  Na + Cl2 -> NaCl'}
    raw = {'left': [], 'right': []}
    for side, txt in zip(('left', 'right'), sides):
        for t in [t.strip() for t in txt.split('+') if t.strip()]:
            raw[side].append(_strip_coef(t))
    if not raw['left'] or not raw['right']:
        return {'error': 'Both sides need at least one species.'}

    closure_notes, species = [], []
    for side in ('left', 'right'):
        for rt in raw[side]:
            if rt[0] != 1:
                closure_notes.append(f'Dropped the leading {rt[0]} on {rt[1]} — the channel ledger finds its own multiplier.')
            comp = _expand_term(rt[1])
            syms = list(comp)
            if len(syms) == 1 and comp[syms[0]] == 1 and syms[0] in DIATOMIC:
                closure_notes.append(f'Free {syms[0]} cannot dangle a channel (closure rule) — normalized to the dimer {syms[0]}2.')
                species.append({'side': side, 'typed': rt[1], 'formula': syms[0] + '2',
                                'comp': {syms[0]: 2}})
                continue
            species.append({'side': side, 'typed': rt[1], 'formula': rt[1], 'comp': comp})

    for sp in species:
        profs = {sym: channel_profile(SYMBOL_TO_Z[sym]) for sym in sp['comp']}
        sp['profiles'] = profs
        sp['mating'] = mate_species(sp['comp'])
        sp['free'] = len(sp['comp']) == 1

    noble_issue = None
    for sp in species:
        if sp['free']:
            continue
        for sym in sp['comp']:
            if sym in NOBLE:
                noble_issue = (f'{sym} is a closed-loop stack (internal recycling complete) '
                               f'— it cannot mate channels into a compound.')

    el_syms = []
    for sp in species:
        for sym in sp['comp']:
            if sym not in el_syms:
                el_syms.append(sym)
    el_syms.sort(key=lambda s: SYMBOL_TO_Z[s])
    matrix = [[(sp['comp'].get(sym, 0)) * (1 if sp['side'] == 'left' else -1) for sp in species]
              for sym in el_syms]
    solution = None if noble_issue else _solve_matrix(matrix)

    flow = {'left': 0.0, 'right': 0.0}
    for idx, sp in enumerate(species):
        sp['coef'] = solution[idx] if solution else 0
        cu = sp['mating']['load'] * sp['coef']
        flow[sp['side']] += cu
        chan = sum(cnt * sp['profiles'][sym]['capacity'] for sym, cnt in sp['comp'].items())
        sp['channels'] = chan

    balanced = None
    if solution:
        def fmt(side):
            return ' + '.join((str(solution[i]) if solution[i] > 1 else '') + sp['formula']
                              for i, sp in enumerate(species) if sp['side'] == side)
        balanced = fmt('left') + '  ->  ' + fmt('right')

    return {'species': species, 'closureNotes': closure_notes, 'elSyms': el_syms,
            'matrix': matrix, 'solution': solution, 'nobleIssue': noble_issue,
            'flow': flow, 'normalized': [sp['formula'] for sp in species],
            'balanced': balanced}

# ----------------------------------------------------------------------------
# IONIC — traditional oxidation-state audit
# ----------------------------------------------------------------------------
EN = {
 'H':2.20,'He':None,'Li':0.98,'Be':1.57,'B':2.04,'C':2.55,'N':3.04,'O':3.44,'F':3.98,'Ne':None,
 'Na':0.93,'Mg':1.31,'Al':1.61,'Si':1.90,'P':2.19,'S':2.58,'Cl':3.16,'Ar':None,
 'K':0.82,'Ca':1.00,'Sc':1.36,'Ti':1.54,'V':1.63,'Cr':1.66,'Mn':1.55,'Fe':1.83,'Co':1.88,'Ni':1.91,
 'Cu':1.90,'Zn':1.65,'Ga':1.81,'Ge':2.01,'As':2.18,'Se':2.55,'Br':2.96,'Kr':3.00,
 'Rb':0.82,'Sr':0.95,'Y':1.22,'Zr':1.33,'Nb':1.60,'Mo':2.16,'Tc':1.90,'Ru':2.20,'Rh':2.28,'Pd':2.20,
 'Ag':1.93,'Cd':1.69,'In':1.78,'Sn':1.96,'Sb':2.05,'Te':2.10,'I':2.66,'Xe':2.60,
 'Cs':0.79,'Ba':0.89,'La':1.10,'Ce':1.12,'Pr':1.13,'Nd':1.14,'Pm':1.13,'Sm':1.17,'Eu':1.20,'Gd':1.20,
 'Tb':1.20,'Dy':1.22,'Ho':1.23,'Er':1.24,'Tm':1.25,'Yb':1.10,'Lu':1.27,'Hf':1.30,'Ta':1.50,'W':2.36,
 'Re':1.90,'Os':2.20,'Ir':2.20,'Pt':2.28,'Au':2.54,'Hg':2.00,'Tl':1.62,'Pb':2.33,'Bi':2.02,'Po':2.00,
 'At':2.20,'Rn':2.20,'Fr':0.70,'Ra':0.90,'Ac':1.10,'Th':1.30,'Pa':1.50,'U':1.38,'Np':1.36,'Pu':1.28,
 'Am':1.13,'Cm':1.28,'Bk':1.30,'Cf':1.30,'Es':1.30,'Fm':1.30,'Md':1.30,'No':1.30}

NONMETAL = {'H','C','N','O','P','S','Se','F','Cl','Br','I','He','Ne','Ar','Kr','Xe','Rn'}
METALLOID = {'B','Si','Ge','As','Sb','Te','Po','At'}

OX = {
 'H':[-1,1],'He':[0],'Li':[1],'Be':[2],'B':[3,-3],'C':[-4,2,4],'N':[-3,3,5],'O':[-2,-1,2],'F':[-1],'Ne':[0],
 'Na':[1],'Mg':[2],'Al':[3],'Si':[4,-4],'P':[-3,3,5],'S':[-2,2,4,6],'Cl':[-1,1,3,5,7],'Ar':[0],
 'K':[1],'Ca':[2],'Sc':[3],'Ti':[3,4,2],'V':[3,4,5,2],'Cr':[3,6,2],'Mn':[2,4,3,7],
 'Fe':[2,3,4,6],'Co':[2,3],'Ni':[2,3],'Cu':[2,1],'Zn':[2],'Ga':[3],'Ge':[4,2],
 'As':[-3,3,5],'Se':[-2,4,6],'Br':[-1,1,5],'Kr':[2],
 'Rb':[1],'Sr':[2],'Y':[3],'Zr':[4],'Nb':[5,3],'Mo':[6,4,3],'Tc':[7,4],'Ru':[3,4,2],
 'Rh':[3,2],'Pd':[2,4],'Ag':[1,2],'Cd':[2],'In':[3],'Sn':[2,4],'Sb':[-3,3,5],
 'Te':[-2,4,6],'I':[-1,1,5,7],'Xe':[2,4,6,8],
 'Cs':[1],'Ba':[2],'La':[3],'Ce':[3,4],'Pr':[3,4],'Nd':[3],'Pm':[3],'Sm':[2,3],'Eu':[2,3],
 'Gd':[3],'Tb':[3,4],'Dy':[3],'Ho':[3],'Er':[3],'Tm':[3],'Yb':[2,3],'Lu':[3],
 'Hf':[4],'Ta':[5],'W':[6,4],'Re':[7,4,6],'Os':[4,6,8],'Ir':[3,4],'Pt':[2,4],
 'Au':[1,3],'Hg':[2,1],'Tl':[1,3],'Pb':[2,4],'Bi':[3,5],'Po':[2,4],'At':[-1,1],'Rn':[2],
 'Fr':[1],'Ra':[2],'Ac':[3],'Th':[4],'Pa':[5,3,4],'U':[6,4,3],'Np':[5,4,3],'Pu':[4,3,6],
 'Am':[3,4,6],'Cm':[3],'Bk':[3,4],'Cf':[3],'Es':[3],'Fm':[3],'Md':[2,3],'No':[2,3],'Lr':[3]}

FIXED = {'Li':1,'Na':1,'K':1,'Rb':1,'Cs':1,'Fr':1,'Be':2,'Mg':2,'Ca':2,'Sr':2,'Ba':2,'Ra':2,
         'Al':3,'F':-1,'O':-2}

_NODE_CAP = 400000

def _is_metal(s):
    return s not in NONMETAL and s not in METALLOID and s in OX

def _gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a or 1

def ionic_solve(elements: List[dict], o_var: bool):
    els = [{'sym': e['sym'], 'n': e['n']} for e in elements]
    assigned, rules, unknowns = {}, [], []
    total = 0
    for e in els:
        s = e['sym']
        if o_var and s == 'O':
            unknowns.append(e)
            continue
        if FIXED.get(s) is not None:
            assigned[s] = {'n': FIXED[s], 'd': 1, 'fixed': True}
            total += FIXED[s] * e['n']
            prefix = 'F is always ' if s == 'F' else ('O is taken as ' if s == 'O' else f'{s} is fixed at ')
            rules.append(prefix + ('+' if FIXED[s] > 0 else '') + str(FIXED[s]) + ' (textbook rule)')
            continue
        if s == 'H':
            all_metals = all(OTHER['sym'] == 'H' or _is_metal(OTHER['sym']) for OTHER in els)
            hv = -1 if all_metals else 1
            assigned['H'] = {'n': hv, 'd': 1, 'fixed': True}
            total += hv * e['n']
            rules.append('H = -1 (metal hydride rule: all other elements are metals)' if hv < 0
                         else 'H = +1 (bonded to nonmetals, textbook rule)')
            continue
        unknowns.append(e)

    if len(els) == 1:
        assigned[els[0]['sym']] = {'n': 0, 'd': 1, 'fixed': True}
        rules.append('Free element: oxidation state 0 (textbook rule)')
        return {'balanced': True, 'net': 0, 'assigned': assigned, 'rules': rules,
                'unknowns': [], 'notes': [], 'mode': 'free'}

    notes = []
    if len(unknowns) == 1:
        u = unknowns[0]
        num, den = -total, u['n']
        g = _gcd(num, den)
        st = {'n': num // g, 'd': den // g}
        assigned[u['sym']] = st
        balanced = True
        val = num / den
        if OX[u['sym']] and any(abs(val - x) < 1e-9 for x in OX[u['sym']]):
            notes.append(f"{u['sym']} solves to {num}/{den} — a listed traditional state.")
        elif not _is_metal(u['sym']) and not any(_is_metal(e['sym']) for e in els):
            notes.append(f"{u['sym']} averages {val:g} per atom — average oxidation state of a covalent molecule.")
        elif _is_metal(u['sym']):
            mx, mn = max(OX[u['sym']]), min(OX[u['sym']])
            if mn < val < mx:
                notes.append(f"{u['sym']} averages {val:g} per atom — MIXED VALENCE (between {mn} and {mx}), classic textbook case (e.g. Fe3O4 = FeO\u00b7Fe2O3).")
            else:
                balanced = False
                notes.append(f"{u['sym']} would need {val:g} — not a recognized oxidation state; formula fails the traditional ionic model.")
        elif o_var and u['sym'] == 'O':
            if abs(val - (-0.5)) < 1e-9:
                notes.append('O averages -1/2 per atom — SUPEROXIDE (O2-, O = -1/2), textbook exception.')
            else:
                balanced = False
                notes.append(f'O would need {val:g} — not a recognized state.')
        else:
            balanced = False
            notes.append(f"{u['sym']} would need {val:g} — not a recognized oxidation state.")
        return {'balanced': balanced, 'net': 0, 'assigned': assigned, 'rules': rules,
                'unknowns': [u['sym']], 'notes': notes, 'mode': 'average'}

    # Cost-ranked DFS
    n_unk = len(unknowns)
    suffix_min = [0] * (n_unk + 1)
    suffix_abs = [0] * (n_unk + 1)
    for i in range(n_unk - 1, -1, -1):
        states = OX[unknowns[i]['sym']]
        suffix_min[i] = suffix_min[i+1] + unknowns[i]['n'] * min(states)
        suffix_abs[i] = suffix_abs[i+1] + unknowns[i]['n'] * max(abs(min(states)), abs(max(states)))
    best = {'zero': None, 'zero_cost': float('inf'), 'abs': None, 'abs_key': float('inf'),
            'abs_net': 0, 'nodes': 0}

    def dfs(i, s, cost, pick):
        best['nodes'] += 1
        if best['nodes'] > _NODE_CAP:
            return
        if i == n_unk:
            if s == 0 and cost < best['zero_cost']:
                best['zero_cost'] = cost
                best['zero'] = list(pick)
            key = abs(s) * 10000 + cost
            if key < best['abs_key']:
                best['abs_key'] = key
                best['abs'] = list(pick)
                best['abs_net'] = s
            return
        if cost >= best['zero_cost']:
            return
        if best['abs_key'] < float('inf') and abs(s) - suffix_abs[i] > best['abs_key'] / 10000:
            return
        for j, st in enumerate(OX[unknowns[i]['sym']]):
            pick.append({'sym': unknowns[i]['sym'], 'st': st})
            dfs(i + 1, s + unknowns[i]['n'] * st, cost + j, pick)
            pick.pop()

    dfs(0, total, 0, [])
    if best['zero']:
        for p in best['zero']:
            assigned[p['sym']] = {'n': p['st'], 'd': 1, 'fixed': False}
        if best['zero_cost'] > 0:
            notes.append(f'Zero-sum found by promoting less-common states (cost {best["zero_cost"]}).')
        return {'balanced': True, 'net': 0, 'assigned': assigned, 'rules': rules,
                'unknowns': [u['sym'] for u in unknowns], 'notes': notes, 'mode': 'search'}
    if best['abs']:
        for p in best['abs']:
            assigned[p['sym']] = {'n': p['st'], 'd': 1, 'fixed': False}
        notes.append('No set of traditional oxidation states sums to zero. Closest assignment nets '
                     + ('+' if best['abs_net'] > 0 else '') + str(best['abs_net']) + '.')
        return {'balanced': False, 'net': best['abs_net'], 'assigned': assigned, 'rules': rules,
                'unknowns': [u['sym'] for u in unknowns], 'notes': notes, 'mode': 'closest'}
    return {'balanced': False, 'net': float('nan'), 'assigned': assigned, 'rules': rules,
            'unknowns': [], 'notes': ['Search budget exceeded.'], 'mode': 'budget'}

def pair_analysis(elements: List[dict]) -> dict:
    pairs = []
    for i in range(len(elements)):
        for j in range(i + 1, len(elements)):
            a, b = elements[i]['sym'], elements[j]['sym']
            if EN.get(a) is None or EN.get(b) is None:
                continue
            d = abs(EN[a] - EN[b])
            pairs.append({'a': a, 'b': b, 'd': d, 'pct': 100 * (1 - math.exp(-(d * d) / 4))})
    pairs.sort(key=lambda p: p['pct'], reverse=True)
    return {'pairs': pairs[:8], 'maxPct': pairs[0]['pct'] if pairs else 0}

def ionic_analyze(raw: str) -> dict:
    f = re.sub(r'[^A-Za-z0-9]', '', raw or '')
    elements, seen = [], {}
    consumed = ''
    for m in re.finditer(r'([A-Z][a-z]*)(\d*)', f):
        consumed += m.group(0)
        if m.group(1) not in OX:
            return {'error': f'Unknown element symbol "{m.group(1)}" in the Builder formula.'}
        n = int(m.group(2)) if m.group(2) else 1
        if m.group(1) in seen:
            elements[seen[m.group(1)]]['n'] += n
            continue
        seen[m.group(1)] = len(elements)
        elements.append({'sym': m.group(1), 'n': n})
    if consumed != f or not elements:
        return {'error': f'Cannot parse "{raw}" — unrecognized characters.'}

    res = ionic_solve(elements, False)
    used_retry = False
    if not res['balanced']:
        if any(e['sym'] == 'O' for e in elements):
            retry = ionic_solve(elements, True)
            if retry['balanced']:
                res, used_retry = retry, True
                o_st = retry['assigned'].get('O')
                if o_st and o_st['n'] / o_st['d'] == -1:
                    res['notes'].append('O exception applied: PEROXIDE (O2^2-, O = -1) — H2O2, Na2O2 family.')
                if o_st and o_st['n'] / o_st['d'] == 2:
                    res['notes'].append('O exception applied: O = +2 when bonded to F (OF2 family).')
            else:
                res['notes'].append('O exceptions (peroxide -1, superoxide -1/2, OF2 +2) were tested and do not balance this formula either.')

    has_metal = any(_is_metal(e['sym']) for e in elements)
    has_nonmetal = any(not _is_metal(e['sym']) for e in elements)
    pa = pair_analysis(elements)
    if res['mode'] == 'free':
        cls = 'free'
        verdict = 'Free element — oxidation state 0, no ionic bonding (textbook rule).'
    elif not has_nonmetal:
        cls = 'metallic'
        verdict = ('Intermetallic / metallic alloy — the traditional ionic model does not apply '
                   '(metallic bonding, shared electron sea; cation sum shown for reference only).')
    elif res['balanced']:
        if has_metal:
            cls = 'ionic'
            verdict = 'Charge-balanced IONIC compound (textbook: metal cation + nonmetal anion, net = 0).'
            if pa['maxPct'] < 50:
                verdict += (f" Note: bond character is only {pa['maxPct']:.0f}% ionic — these bonds are "
                            'substantially covalent (borderline ionic/covalent case).')
        else:
            cls = 'covalent'
            verdict = ('Covalent molecule — oxidation states balance to zero, but electrons are shared, '
                       'not transferred (no metal cation present).')
    else:
        cls = 'bad'
        if res['mode'] == 'closest':
            verdict = ('NOT charge-balanced under the traditional ionic model (best assignment nets '
                       + ('+' if res['net'] > 0 else '') + f'{round(res["net"]*100)/100}'
                       + '). This formula sits outside the simple electron-transfer picture.')
        else:
            verdict = 'NOT charge-balanced under the traditional ionic model.'

    transfer = None
    pos_sum = 0.0
    for e in elements:
        st = res['assigned'].get(e['sym'])
        if not st:
            continue
        v = st['n'] / st['d'] * e['n']
        if v > 0:
            pos_sum += v
    if res['balanced'] and has_metal and has_nonmetal and pos_sum > 0:
        transfer = pos_sum

    return {'formula': f, 'elements': elements, 'assigned': res['assigned'], 'rules': res['rules'],
            'notes': res['notes'], 'balanced': res['balanced'], 'net': res['net'],
            'class': cls, 'verdict': verdict, 'transfer': transfer, 'pairs': pa['pairs'],
            'usedRetry': used_retry, 'unknowns': res.get('unknowns', [])}

# ----------------------------------------------------------------------------
# Placement (plain-v3 math, mirrors the JS collision-free builder)
# ----------------------------------------------------------------------------
def _v3(x, y, z): return (x, y, z)
def _v3sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def _v3add(a, b): return (a[0]+b[0], a[1]+b[1], a[2]+b[2])
def _v3mul(a, s): return (a[0]*s, a[1]*s, a[2]*s)
def _v3len(a): return math.sqrt(a[0]**2 + a[1]**2 + a[2]**2)
def _v3norm(a):
    l = _v3len(a) or 1
    return _v3mul(a, 1 / l)
def _v3cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

def atom_clearance(zA: int, zB: int) -> float:
    return 14 + slot_count(ELEMENTS[zA]['slots']['core']) * 2 + slot_count(ELEMENTS[zB]['slots']['core']) * 2

def spot_free(aP, zs, pos, z) -> bool:
    for i in range(len(aP)):
        if _v3len(_v3sub(pos, aP[i])) < atom_clearance(z, zs[i]):
            return False
    return True

def find_open_spot(aP, zs, frm, dir_vec, z, base_dist, rng=None):
    rng = rng or random
    d = _v3norm(dir_vec)
    for s in range(12):                                        # 1) walk straight out
        c = _v3add(frm, _v3mul(d, base_dist + s * 9))
        if spot_free(aP, zs, c, z):
            return c
    up = (0, 1, 0) if abs(d[1]) < 0.9 else (1, 0, 0)
    t1 = _v3norm(_v3cross(d, up))
    t2 = _v3cross(d, t1)
    for s in range(1, 10):                                     # 2) widening cone around the hook
        ang = s * 0.3
        ca, sa = math.cos(ang), math.sin(ang)
        dist = base_dist * (1 + 0.25 * s)
        n_az = 2 * s + 3
        for k in range(n_az):
            az = (2 * math.pi * k) / n_az
            perp = _v3add(_v3mul(t1, math.cos(az)), _v3mul(t2, math.sin(az)))
            rd = _v3norm(_v3add(_v3mul(d, ca), _v3mul(perp, sa)))
            c = _v3add(frm, _v3mul(rd, dist))
            if spot_free(aP, zs, c, z):
                return c
    for s in range(24):                                        # 3) last resort — random shell
        rr = base_dist + 40 + s * 6
        c = _v3(frm[0] + (rng.random() - 0.5) * 2 * rr,
                frm[1] + (rng.random() - 0.5) * 2 * rr,
                frm[2] + (rng.random() - 0.5) * 2 * rr)
        if spot_free(aP, zs, c, z):
            return c
    return _v3add(frm, _v3mul(d, base_dist + 120))

def relax_overlaps(aP, zs):
    """In-place field mutation (list of [x,y,z] lists)."""
    for _ in range(60):
        moved = False
        for i in range(len(aP)):
            for j in range(i + 1, len(aP)):
                dv = _v3sub(aP[j], aP[i])
                d = _v3len(dv)
                mn = atom_clearance(zs[i], zs[j])
                if d >= mn:
                    continue
                if d < 0.001:
                    dv, d = (1, 0.2, 0.4), _v3len((1, 0.2, 0.4))
                dv = _v3mul(dv, 1 / d)
                push = (mn - d) / 2 + 0.5
                aP[i] = [aP[i][0] - dv[0]*push, aP[i][1] - dv[1]*push, aP[i][2] - dv[2]*push]
                aP[j] = [aP[j][0] + dv[0]*push, aP[j][1] + dv[1]*push, aP[j][2] + dv[2]*push]
                moved = True
        if not moved:
            break
    return aP

# ----------------------------------------------------------------------------
# Molecule builder (formula-level; 3D positions returned for mbn_3d)
# ----------------------------------------------------------------------------
def determine_direction(frm, to) -> str:
    delta = _v3sub(to, frm)
    ax, ay, az = abs(delta[0]), abs(delta[1]), abs(delta[2])
    if ax >= ay and ax >= az:
        return 'E' if delta[0] >= 0 else 'W'
    if ay >= ax and ay >= az:
        return 'N' if delta[1] >= 0 else 'S'
    return 'F' if delta[2] >= 0 else 'B'

def build_molecule(formula: str, seed: int = 42) -> dict:
    """Mirrors buildMolecule(): greedy findBestBond placement + relaxation.
    Returns atoms (id, z, position, occupiedDirs), bonds, MBN report lines, IE1s."""
    rng = random.Random(seed)
    f = re.sub(r'[^A-Za-z0-9]', '', (formula or '').strip())
    pa = parse_formula(f)
    if not pa:
        return {'formula': f, 'atoms': [], 'bonds': [], 'report': [], 'ie1': []}
    atoms = []            # {id, z, position(list), occupiedDirs(set)}
    aP = [[0.0, 0.0, 0.0]]
    oD = {1: set()}
    zs_arr = [p['z'] for p in pa]
    bond_cache = {}
    bonds = []
    report = [f"<b>MBN for {f}:</b>"]
    for idx in range(1, len(pa)):
        ad = pa[idx]
        bB, bI = None, -1
        for bi in range(idx):
            bZ, b_id = pa[bi]['z'], bi + 1
            oc = oD.get(b_id, set())
            cache_key = (bZ, ad['z'], tuple(sorted(oc)))
            if cache_key in bond_cache:
                bd = bond_cache[cache_key]
            else:
                bd = find_best_bond(bZ, ad['z'], oc, set())
                bond_cache[cache_key] = bd
            if bd and bd['bondStatus'] != 'invalid' and (not bB or bd['strength'] > bB['strength']):
                bB, bI = bd, bi
        if bB:
            b_ps = aP[bI]
            dirv = DIR_VECTORS[bB['dirA']]
            dist = (22 + slot_count(ELEMENTS[pa[bI]['z']]['slots']['core']) * 2
                    + slot_count(ELEMENTS[ad['z']]['slots']['core']) * 2)
            bpo = find_open_spot(aP, zs_arr, tuple(b_ps), dirv, ad['z'], dist, rng)
            new_pos = [bpo[0], bpo[1], bpo[2]]
            oD.setdefault(bI + 1, set()).add(bB['dirA'])
            oD[idx + 1] = {bB['dirB']}
            sA, sB = bB['slotA'], bB['slotB']
            ha = '/' + sA['hook'] if sA['hook'] != 'none' else ''
            hb = '/' + sB['hook'] if sB['hook'] != 'none' else ''
            report.append(f"{pa[bI]['label']} {bB['prefix']}[{bB['dirA']}:{sA['size']}/{sA['spin']}{ha}]"
                          f">[{bB['dirB']}:{sB['size']}/{sB['spin']}{hb}] {ad['label']} "
                          f"({format_charge_flow_strength(bB['strength'])})")
            bonds.append({'from': bI, 'to': idx, 'dirA': bB['dirA'], 'dirB': bB['dirB'],
                          'strength': bB['strength'], 'bondStatus': bB['bondStatus'],
                          'slotA': sA, 'slotB': sB,
                          'throughCharge': (bB['dirA'] == 'N' and bB['dirB'] == 'S')
                                           or (bB['dirA'] == 'S' and bB['dirB'] == 'N')})
            aP.append(new_pos)
        else:
            ang = ((idx - 1) / max(1, len(pa) - 1)) * math.pi * 2
            rD = 25 + slot_count(ELEMENTS[ad['z']]['slots']['core']) * 2
            fr = find_open_spot(aP, zs_arr, (0, 0, 0),
                                (math.cos(ang), 0, math.sin(ang)), ad['z'], rD, rng)
            aP.append([fr[0], fr[1], fr[2]])
            oD[idx + 1] = set()
            report.append(f"{ad['label']}: No valid MBN")
        atoms.append({'id': idx + 1, 'z': pa[idx]['z'], 'position': aP[-1],
                      'occupiedDirs': oD.get(idx + 1, set())})
    # First atom (index 0)
    atoms.insert(0, {'id': 1, 'z': pa[0]['z'], 'position': [0.0, 0.0, 0.0],
                     'occupiedDirs': oD.get(1, set())})
    relax_overlaps(aP, zs_arr)
    for i, a in enumerate(atoms):
        a['position'] = [aP[i][0], aP[i][1], aP[i][2]]
    ie1 = [MQ.calculate_ie1(ELEMENTS[a['z']]['slots'], ELEMENTS[a['z']]['dirs'], a['occupiedDirs'])
           for a in atoms]
    return {'formula': formula_from_atoms(atoms), 'atoms': atoms, 'bonds': bonds,
            'report': report, 'ie1': ie1}

# ----------------------------------------------------------------------------
# Layout checker
# ----------------------------------------------------------------------------
def validate_layout_atoms(atoms: List[dict]) -> dict:
    if not atoms:
        return {'score': 0, 'bonds': [], 'warnings': [], 'suggestions': []}
    r = {'score': 0, 'bonds': [], 'warnings': [], 'suggestions': []}
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            a, b = atoms[i], atoms[j]
            d = _v3len(_v3sub(tuple(b['position']), tuple(a['position'])))
            br = 25 + slot_count(ELEMENTS[a['z']]['slots']['core']) * 2 + slot_count(ELEMENTS[b['z']]['slots']['core']) * 2
            if d < br * 1.5:
                dA = determine_direction(tuple(a['position']), tuple(b['position']))
                dB = determine_direction(tuple(b['position']), tuple(a['position']))
                mb = next((x for x in analyze_mbn(a['z'], b['z'])
                           if x['dirA'] == dA and x['dirB'] == dB), None)
                if mb:
                    r['bonds'].append({'atomA': a, 'atomB': b, 'dirA': mb['dirA'], 'dirB': mb['dirB'],
                                       'slotA': mb['slotA'], 'slotB': mb['slotB'],
                                       'bondType': mb['bondType'], 'bondStatus': mb['bondStatus'],
                                       'prefix': mb['prefix'], 'strength': mb['strength'],
                                       'mbnStr': mb['mbnStr'], 'spatialDir': dA, 'distance': d})
                    nameA, nameB = ELEMENTS[a['z']]['name'], ELEMENTS[b['z']]['name']
                    if mb['bondStatus'] == 'invalid':
                        emA, emB = mb['slotA']['em'] > 0.2, mb['slotB']['em'] > 0.2
                        inA, inB = mb['slotA']['intake'] > 0.2, mb['slotB']['intake'] > 0.2
                        if (emA and emB) or (inA and inB):
                            r['warnings'].append(f'{nameA}<->{nameB}: Polar Repulsion ({dA}-{dB})')
                        elif mb['slotA']['spin'] == mb['slotB']['spin']:
                            r['warnings'].append(f'{nameA}<->{nameB}: Carousel Spin Clash ({dA}-{dB})')
                        else:
                            r['warnings'].append(f'{nameA}<->{nameB}: Blocked {dA}-{dB}')
                    elif mb['bondStatus'] == 'slip':
                        r['warnings'].append(f'{nameA}<->{nameB}: Slip {dA}-{dB}')
                        r['suggestions'].append(f'Rotate {nameB}.')
                    elif mb['bondStatus'] == 'weak':
                        r['suggestions'].append(f'{nameA}<->{nameB}: Weak ({dA}).')
    du = {a['id']: set() for a in atoms}
    for b in r['bonds']:
        if b['dirA'] in du[b['atomA']['id']]:
            r['warnings'].append(f"{ELEMENTS[b['atomA']['z']]['name']}: {b['dirA']} multi!")
        if b['dirB'] in du[b['atomB']['id']]:
            r['warnings'].append(f"{ELEMENTS[b['atomB']['z']]['name']}: {b['dirB']} multi!")
        du[b['atomA']['id']].add(b['dirA'])
        du[b['atomB']['id']].add(b['dirB'])
    r['score'] = MQ.layout_score(r['bonds'], len(atoms))
    if r['score'] >= 70:
        r['suggestions'].insert(0, 'Well-aligned per MBN.')
    elif r['score'] >= 40:
        r['suggestions'].insert(0, 'Moderate. Try Auto-Align.')
    else:
        r['suggestions'].insert(0, 'Poor. Use Auto-Align.')
    return r

# ----------------------------------------------------------------------------
# Charge-NMR
# ----------------------------------------------------------------------------
NMR_MULT_NAMES = ['Singlet', 'Doublet', 'Triplet', 'Quartet', 'Quintet', 'Sextet', 'Septet', 'Octet']

def run_nmr(mol_atoms: List[dict], current_z: Optional[int] = None) -> List[dict]:
    atoms = mol_atoms if mol_atoms else (
        [{'id': 1, 'z': current_z, 'position': [0, 0, 0], 'occupiedDirs': set()}] if current_z else [])
    peaks = []
    bond_radius = 35
    for i, atom in enumerate(atoms):
        el = ELEMENTS.get(atom['z'])
        if not el or el['dirs']['N']['spin'] != '+':
            continue
        ppm = 0.5 + (el['thruCh'] * 5) + (el['charge']['nEm'] * 10)
        active_neighbors = 0
        for j, other in enumerate(atoms):
            if i == j:
                continue
            dist = _v3len(_v3sub(tuple(other['position']), tuple(atom['position'])))
            if dist < bond_radius:
                other_el = ELEMENTS.get(other['z'])
                if other_el and other_el['dirs']['N']['spin'] == '+':
                    active_neighbors += 1
        mult = active_neighbors + 1
        peaks.append({'symbol': el['name'], 'z': atom['z'],
                      'ppm': min(12, max(0, ppm)),
                      'multiplicity': NMR_MULT_NAMES[mult - 1] if mult <= 8 else f'{mult-1}-plet',
                      'activeNeighbors': active_neighbors})
    return peaks

# ----------------------------------------------------------------------------
# Cypher export (same string format as exportToCypher in the source)
# ----------------------------------------------------------------------------
def export_to_cypher(formula: str, mol: dict) -> str:
    res = validate_layout_atoms(mol['atoms'])
    f = re.sub(r'[^A-Za-z0-9]', '', (formula or '').strip())
    out = '// Cypher script generated from Miles Mathis MBN Dynamics\n'
    out += f'// Molecule: {f}\n'
    out += '// Clear existing graph (optional): MATCH (n) DETACH DELETE n;\n\n'
    for a in mol['atoms']:
        el = ELEMENTS[a['z']]
        ie1 = MQ.calculate_ie1(el['slots'], el['dirs'], a['occupiedDirs'])
        core_size = slot_count(el['slots']['core'])
        out += (f"CREATE (a{a['id']}:Atom {{id:{a['id']}, element:'{el['name']}', "
                f"formula:'{f}', z:{a['z']}, coreSize:{core_size}, ie1:{ie1:.1f}}});\n")
    out += '\n'
    for b in res['bonds']:
        is_through = (b['dirA'] == 'N' and b['dirB'] == 'S') or (b['dirA'] == 'S' and b['dirB'] == 'N')
        bond_type = 'Through-Charge' if is_through else 'Carousel Interlock'
        aid_a, aid_b = b['atomA']['id'], b['atomB']['id']
        out += (f"MATCH (a{aid_a}:Atom), (a{aid_b}:Atom) "
                f"WHERE a{aid_a}.id = {aid_a} AND a{aid_b}.id = {aid_b} ")
        out += (f"CREATE (a{aid_a})-[:BONDED_TO {{dirA:'{b['dirA']}', dirB:'{b['dirB']}', "
                f"bondType:'{bond_type}', spinA:'{b['slotA']['spin']}', spinB:'{b['slotB']['spin']}', "
                f"hookA:'{b['slotA']['hook']}', hookB:'{b['slotB']['hook']}', "
                f"strength:{b['strength']}, status:'{b['bondStatus']}'"
                f"}}]->(a{aid_b});\n")
    return out
