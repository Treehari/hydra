#!/usr/bin/env python3
"""
Plan v3 GSVA Pathway Dynamics Pipeline for Hydra vulgaris GSE127279.

Implements:
1. Filtering & hygiene (TPM >= 1.0 in >= 2 samples, no TPM renormalization, log2(TPM+1)).
2. Depth / zero-count QC (fastq_mb_total, r2/r1 ratio, exact zeros, quantiles, Reg Spearman, qsmooth check).
3. Broadened ComBat leakage audit (cond_a + cond_b).
4. DAG-propagated (is_a + part_of ONLY), metazoan-filtered, overlap-deduplicated GO pathways.
5. Exact Hanzelmann et al. (2013) GSVA (kcdf="Gaussian", h=sd/4 ddof=1, tau=1, mx.diff=True)
   over ALL 17,064 expressed genes: pooled-40, arm-separate, and leak-masked.
6. Statistically valid dynamics (unbiased dot-product estimator, Ledoit-Wolf shrinkage Mahalanobis,
   exact t0-inclusive noise bands, step-SNR > 2.0 gating, cross-arm nearest stage, Bud S3-S10 sensitivity,
   PCA fit strictly on 30 Bud+Reg samples with separate adult body-map projection).
7. Verified single-marker sanity panel & unsupervised unannotated TRG track.

Does NOT modify any raw data files, scripts/pathway_dynamics.py, or Data/RNA-seq/pathway_dynamics/.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Dict, List, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import ndtr
from sklearn.covariance import LedoitWolf
from sklearn.decomposition import PCA


# ---------------------------------------------------------------------------
# Paths & constants
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "Data" / "RNA-seq"
OUT_DIR = DATA_DIR / "gsva_v3"

TPM_PATH = DATA_DIR / "GSE127279_Hydra_TPM.txt.gz"
B2G_PATH = DATA_DIR / "hydra2_blast2go_results.tsv"
META_PATH = DATA_DIR / "GSE127279_combined.csv"
OBO_PATH = DATA_DIR / "go-basic.obo"

MIN_TPM = 1.0
MIN_SAMPLES = 2
MIN_PATHWAY_SIZE = 10
MAX_PATHWAY_SIZE = 500
OVERLAP_COEFF_MAX = 0.70

REG_STAGES = [
    ("Reg_RNA_0hr", 0),
    ("Reg_RNA_2hr", 2),
    ("Reg_RNA_4hr", 4),
    ("Reg_RNA_6hr", 6),
    ("Reg_RNA_12hr", 12),
    ("Reg_RNA_24hr", 24),
    ("Reg_RNA_48hr", 48),
]
BUD_STAGES = [
    ("Bud_RNA_Stage1", 1),
    ("Bud_RNA_Stage3", 3),
    ("Bud_RNA_Stage4", 4),
    ("Bud_RNA_Stage5", 5),
    ("Bud_RNA_Stage6", 6),
    ("Bud_RNA_Stage7", 7),
    ("Bud_RNA_Stage8", 8),
    ("Bud_RNA_Stage10", 10),
]
ADULT_TISSUES = [
    "BodyColumn",
    "BuddingZone",
    "Foot",
    "Hypostome",
    "Tentacles",
]

# Non-metazoan genera (plants, fungi, protists, bacteria, archaea)
NON_METAZOAN_GENERA = sorted(
    {
        # Plants / green algae
        "Arabidopsis",
        "Oryza",
        "Zea",
        "Glycine",
        "Nicotiana",
        "Solanum",
        "Triticum",
        "Pisum",
        "Brassica",
        "Hordeum",
        "Avena",
        "Spinacia",
        "Vitis",
        "Populus",
        "Medicago",
        "Phaseolus",
        "Cucumis",
        "Citrus",
        "Malus",
        "Helianthus",
        "Gossypium",
        "Lycopersicon",
        "Sorghum",
        "Secale",
        "Physcomitrella",
        "Physcomitrium",
        "Selaginella",
        "Marchantia",
        "Ricinus",
        "Lotus",
        "Capsicum",
        "Lactuca",
        "Beta",
        "Daucus",
        "Allium",
        "Lilium",
        "Petunia",
        "Antirrhinum",
        "Prunus",
        "Fragaria",
        "Carica",
        "Vigna",
        "Cicer",
        "Arachis",
        "Linum",
        "Picea",
        "Pinus",
        "Chlamydomonas",
        "Volvox",
        "Ostreococcus",
        "Micromonas",
        "Chlorella",
        "Dunaliella",
        "Phaeodactylum",
        "Thalassiosira",
        # Fungi
        "Saccharomyces",
        "Schizosaccharomyces",
        "Candida",
        "Aspergillus",
        "Neurospora",
        "Cryptococcus",
        "Ustilago",
        "Fusarium",
        "Magnaporthe",
        "Botrytis",
        "Penicillium",
        "Kluyveromyces",
        "Pichia",
        "Komagataella",
        "Yarrowia",
        "Debaryomyces",
        "Hansenula",
        "Emericella",
        "Neosartorya",
        "Trichoderma",
        "Chaetomium",
        "Podospora",
        "Sordaria",
        "Coprinopsis",
        "Phanerochaete",
        "Agaricus",
        "Laccaria",
        "Malassezia",
        "Rhizopus",
        "Mucor",
        "Phycomyces",
        "Batrachochytrium",
        "Encephalitozoon",
        "Pneumocystis",
        "Histoplasma",
        "Coccidioides",
        "Paracoccidioides",
        "Alternaria",
        "Colletotrichum",
        "Gibberella",
        "Sclerotinia",
        "Zymoseptoria",
        "Mycosphaerella",
        "Puccinia",
        "Melampsora",
        "Ashbya",
        "Eremothecium",
        "Vanderwaltozyma",
        "Lachancea",
        "Zygosaccharomyces",
        "Ogataea",
        "Scheffersomyces",
        "Lodderomyces",
        "Talaromyces",
        "Bipolaris",
        "Ajellomyces",
        "Arthroderma",
        "Trichophyton",
        "Verticillium",
        "Nectria",
        "Exophiala",
        "Claviceps",
        "Sporothrix",
        # Protists / amoebae / apicomplexans / kinetoplastids / ciliates
        "Plasmodium",
        "Dictyostelium",
        "Polysphondylium",
        "Trypanosoma",
        "Leishmania",
        "Tetrahymena",
        "Paramecium",
        "Toxoplasma",
        "Giardia",
        "Entamoeba",
        "Acanthamoeba",
        "Naegleria",
        "Trichomonas",
        "Cryptosporidium",
        "Eimeria",
        "Babesia",
        "Theileria",
        "Neospora",
        "Monosiga",
        "Capsaspora",
        "Phytophthora",
        "Pythium",
        "Saprolegnia",
        "Ectocarpus",
        "Euglena",
        "Cyanidioschyzon",
        "Galdieria",
        "Perkinsus",
        "Oxytricha",
        "Stylonychia",
        "Ichthyophthirius",
        "Thalassiosira",
        # Bacteria & Archaea
        "Escherichia",
        "Bacillus",
        "Rickettsia",
        "Mycobacterium",
        "Pseudomonas",
        "Vibrio",
        "Synechocystis",
        "Synechococcus",
        "Clostridium",
        "Streptomyces",
        "Staphylococcus",
        "Salmonella",
        "Rhizobium",
        "Sinorhizobium",
        "Mesorhizobium",
        "Bradyrhizobium",
        "Agrobacterium",
        "Borrelia",
        "Burkholderia",
        "Aeromonas",
        "Klebsiella",
        "Shigella",
        "Yersinia",
        "Proteus",
        "Enterobacter",
        "Serratia",
        "Erwinia",
        "Citrobacter",
        "Haemophilus",
        "Pasteurella",
        "Neisseria",
        "Bordetella",
        "Legionella",
        "Coxiella",
        "Francisella",
        "Brucella",
        "Bartonella",
        "Helicobacter",
        "Campylobacter",
        "Wolinella",
        "Chlamydia",
        "Chlamydophila",
        "Treponema",
        "Leptospira",
        "Mycoplasma",
        "Ureaplasma",
        "Streptococcus",
        "Lactococcus",
        "Lactobacillus",
        "Enterococcus",
        "Listeria",
        "Corynebacterium",
        "Nocardia",
        "Rhodococcus",
        "Bifidobacterium",
        "Propionibacterium",
        "Micrococcus",
        "Arthrobacter",
        "Bacteroides",
        "Porphyromonas",
        "Prevotella",
        "Fusobacterium",
        "Flavobacterium",
        "Cytophaga",
        "Deinococcus",
        "Thermus",
        "Thermotoga",
        "Aquifex",
        "Chlorobium",
        "Rhodobacter",
        "Rhodospirillum",
        "Caulobacter",
        "Zymomonas",
        "Xanthomonas",
        "Xylella",
        "Ralstonia",
        "Cupriavidus",
        "Alcaligenes",
        "Acinetobacter",
        "Moraxella",
        "Shewanella",
        "Photobacterium",
        "Alteromonas",
        "Pseudoalteromonas",
        "Azotobacter",
        "Methylococcus",
        "Nitrosomonas",
        "Nitrobacter",
        "Geobacter",
        "Desulfovibrio",
        "Anabaena",
        "Nostoc",
        "Prochlorococcus",
        "Gloeobacter",
        "Microcystis",
        "Thermosynechococcus",
        "Arthrospira",
        "Methanocaldococcus",
        "Methanococcus",
        "Methanothermobacter",
        "Methanosarcina",
        "Methanobrevibacter",
        "Pyrococcus",
        "Thermococcus",
        "Sulfolobus",
        "Archaeoglobus",
        "Halobacterium",
        "Haloferax",
        "Thermoplasma",
        "Ferroplasma",
        "Pyrobaculum",
        "Aeropyrum",
        "Ignicoccus",
        "Nanoarchaeum",
        "Paenibacillus",
        "Geobacillus",
        "Oceanobacillus",
        "Brevibacillus",
        "Sporosarcina",
        "Caldicellulosiruptor",
        "Thermoanaerobacter",
        "Acidithiobacillus",
        "Polaromonas",
        "Azoarcus",
        "Thauera",
        "Chromobacterium",
        "Saccharopolyspora",
        "Frankia",
        "Kitasatospora",
        "Salinispora",
        "Actinoplanes",
        "Micromonospora",
        "Gluconobacter",
        "Komagataeibacter",
        "Sphingomonas",
        "Novosphingobium",
        "Methylobacterium",
        "Wolbachia",
        "Ehrlichia",
        "Anaplasma",
        "Orientia",
        "Pantoea",
        "Photorhabdus",
        "Xenorhabdus",
        "Pectobacterium",
        "Dickeya",
        "Edwardsiella",
        "Cronobacter",
        "Stenotrophomonas",
        "Lysobacter",
        "Myxococcus",
        "Stigmatella",
        "Sorangium",
        "Acidovorax",
        "Delftia",
        "Comamonas",
        "Variovorax",
        "Thiobacillus",
        "Thiomicrospira",
        "Chromohalobacter",
        "Halomonas",
        "Marinobacter",
        "Colwellia",
        "Psychrobacter",
        "Idiomarinaceae",
        "Verrucomicrobium",
        "Planctomyces",
        "Rhodopirellula",
        "Kuenenia",
        "Chloroflexus",
        "Roseiflexus",
        "Dehalococcoides",
        "Herpetosiphon",
        "Salinibacter",
        "Pedobacter",
        "Capnocytophaga",
        "Prevotellaceae",
        "Fibrobacter",
        "Veillonella",
        "Peptostreptococcus",
        "Ruminococcus",
        "Eubacterium",
        "Faecalibacterium",
        "Roseburia",
        "Weissella",
        "Leuconostoc",
        "Pediococcus",
        "Oenococcus",
        "Macrococcus",
        "Exiguobacterium",
        "Planococcus",
        "Kurthia",
        "Lysinibacillus",
        "Alicyclobacillus",
        "Desulfitobacterium",
        "Carboxydothermus",
        "Moorella",
        "Symbiobacterium",
        "Heliobacterium",
        "Caldanaerobacter",
        "Finegoldia",
        "Anaerococcus",
        "Parvimonas",
        "Erysipelothrix",
        "Holdemania",
        "Catenibacterium",
        "Coriobacterium",
        "Atopobium",
        "Eggerthella",
        "Slackia",
        "Cellulomonas",
        "Leifsonia",
        "Clavibacter",
        "Rathayibacter",
        "Tropheryma",
        "Kocuria",
        "Rothia",
        "Gordonia",
        "Tsukamurella",
        "Dietzia",
        "Nocardioides",
        "Kribbella",
        "Thermobifida",
        "Streptosporangium",
        "Thermomonospora",
        "Actinomyces",
        "Mobiluncus",
        "Gardnerella",
        "Sanguibacter",
        "Brevibacterium",
        "Brachybacterium",
        "Beutenbergia",
        "Jonesia",
        "Kineococcus",
        "Geodermatophilus",
        "Rubrobacter",
        "Acidimicrobium",
        "Conexibacter",
        "Sphaerobacter",
        "Synergistes",
        "Elusimicrobium",
        "Gemmatimonas",
        "Acidobacterium",
        "Solibacter",
        "Nitrospira",
        "Thermodesulfovibrio",
        "Coprothermobacter",
        "Dictyoglomus",
        "Caldisericum",
        "Chrysiogenes",
        "Deferribacter",
        "Denitrovibrio",
        "Caldithrix",
        "Fervidobacterium",
        "Petrotoga",
        "Kosmotoga",
        "Marinitoga",
        "Thermosipho",
        "Sulfurihydrogenibium",
        "Persephonella",
        "Hydrogenobacter",
        "Hydrogenobaculum",
        "Sulfurovum",
        "Sulfurimonas",
        "Nitratiruptor",
        "Arcobacter",
        "Nautilia",
        "Caminibacter",
        "Waddlia",
        "Protochlamydia",
        "Parachlamydia",
        "Simkania",
        "Brachyspira",
        "Spirochaeta",
        "Turneriella",
        "Opitutus",
        "Akkermansia",
        "Methylacidiphilum",
        "Lentisphaera",
        "Victivallis",
        "Ktedonobacter",
        "Thermomicrobium",
        "Anaerolinea",
        "Caldilinea",
        "Bellilinea",
        "Levilinea",
        "Longilinea",
        "Methanospirillum",
        "Methanocorpusculum",
        "Methanoculleus",
        "Methanoregula",
        "Methanosaeta",
        "Methanococcoides",
        "Methanolobus",
        "Methanohalophilus",
        "Methanohalobium",
        "Methanosphaera",
        "Methanopyrus",
        "Halorubrum",
        "Haloarcula",
        "Halalkalicoccus",
        "Natronomonas",
        "Halogeometricum",
        "Halomicrobium",
        "Halopiger",
        "Halorhabdus",
        "Haloterrigena",
        "Natrialba",
        "Natrinema",
        "Picrophilus",
        "Ferroglobus",
        "Staphylothermus",
        "Hyperthermus",
        "Pyrodictium",
        "Thermoproteus",
        "Caldivirga",
        "Vulcanisaeta",
        "Thermofilum",
        "Desulfurococcus",
        "Metallosphaera",
        "Acidianus",
        "Sulfolobaceae",
        "Nitrosopumilus",
        "Cenarchaeum",
        "Korarchaeum",
        "Korarchaeota",
        "Crenarchaeum",
        "Datura",
        "Craterostigma",
        "Avian",
        "FBR murine",
    }
)
NON_METAZOAN_GENUS_RE = re.compile(
    r"OS=(?:(?:"
    + "|".join(re.escape(g) for g in NON_METAZOAN_GENERA)
    + r")\b|[^|]*\b(?:virus|retrovirus|phage|bacteriophage|viroid)\b)",
    re.IGNORECASE,
)

# Extra fallback check on UniProt entry suffix / species keywords for rare non-metazoans
NON_METAZOAN_ENTRY_SUFFIXES = (
    "_ARATH",
    "_ORYSJ",
    "_ORYSI",
    "_MAIZE",
    "_SOYBN",
    "_TOBAC",
    "_SOLTU",
    "_SOLLC",
    "_WHEAT",
    "_PEA",
    "_BRANA",
    "_HORVV",
    "_YEAST",
    "_SCHPO",
    "_CANAL",
    "_EMENI",
    "_ASPFC",
    "_ASPFU",
    "_NEUCR",
    "_CRYNB",
    "_CRYNJ",
    "_USTMA",
    "_PLAF7",
    "_PLABA",
    "_DICDI",
    "_TRYBB",
    "_TRYCR",
    "_LEIMA",
    "_LEIIN",
    "_TETTS",
    "_PARTE",
    "_TOXGO",
    "_CHLRE",
    "_ECOLI",
    "_ECOL6",
    "_BACSU",
    "_RICPR",
    "_MYCTU",
    "_MYCBO",
    "_PSEAE",
    "_VIBCH",
    "_SYNY3",
    "_CLOBO",
    "_STRCO",
    "_STAAU",
    "_SALTY",
    "_RHIME",
    "_BORBU",
    "_BURPS",
    "_AERHY",
    "_LEGP1",
    "_SHIFL",
    "_YERPE",
    "_KLEPN",
    "_NEIGO",
    "_HAEIN",
    "_HELPY",
    "_CAMJE",
    "_STRPN",
    "_LACLA",
    "_LISMO",
    "_CORGL",
    "_MAGGR",
    "_GIBZE",
    "_BOTFB",
    "_KLULA",
    "_PICPA",
    "_YARLI",
    "_ENTHI",
    "_GIAIC",
    "_PHYIN",
    "_PHYP3",
    "_ACACA",
    "_MONBE",
)

# Manual exclusion patterns for Endopeptidase_inhib (GO:0004866)
# Note: Blast2GO concatenates UniProt entry IDs directly to descriptions (no trailing \b).
ENDOPEPTIDASE_INHIB_EXCL_PATTERNS = [
    r"(?:^|\W)UCHL\w*",
    r"(?:^|\W)UBP\w*",
    r"(?:^|\W)PCSK\w*",
    r"(?:^|\W)FURIN",
    r"(?:^|\W)NEC\d*",
    r"(?:^|\W)FRAS1",
    r"(?:^|\W)CO6A3",
    r"(?:^|\W)A4_CAEEL",
    r"(?:^|\W)SAX_LITCT",
    r"(?:^|\W)UBE2O\w*",
]
ENDOPEPTIDASE_INHIB_EXCL_RE = re.compile(
    "|".join(ENDOPEPTIDASE_INHIB_EXCL_PATTERNS), re.IGNORECASE
)

# Candidate GO definitions: (name, include_go_id, exclude_go_id_or_None, notes)
CANDIDATE_PATHWAYS = [
    ("Wnt_canonical", "GO:0060070", None, "Canonical Wnt signaling pathway"),
    ("Wnt_other", "GO:0016055", "GO:0060070", "Wnt signaling pathway minus canonical GO:0060070"),
    ("AP_patterning", "GO:0009952", None, "Anterior/posterior pattern specification"),
    ("MAPK_cascade", "GO:0000165", None, "MAPK cascade"),
    ("ERK_cascade", "GO:0070371", None, "Candidate child of MAPK_cascade; drop if overlap > 0.70"),
    ("Stress_MAPK", "GO:0051403", None, "Candidate child of MAPK_cascade; drop if overlap > 0.70"),
    ("MAPK_pos_reg", "GO:0043406", None, "Positive regulation of MAP kinase activity"),
    ("MAPK_neg_reg", "GO:0043407", None, "Negative regulation of MAP kinase activity"),
    ("Innate_immune", "GO:0045087", None, "Innate immune response"),
    ("Oxidative_stress", "GO:0006979", None, "Response to oxidative stress"),
    ("Endopeptidase_inhib", "GO:0004866", None, "Endopeptidase inhibitor activity (manual excl; drop if n<10)"),
    ("ECM_organization", "GO:0030198", None, "Extracellular matrix organization"),
    ("Proteolysis", "GO:0006508", None, "Proteolysis"),
    ("K_ion_transport", "GO:0006813", None, "Potassium ion transport (multi-tissue differentiation axis)"),
    ("GPCR_signaling", "GO:0007186", None, "G protein-coupled receptor signaling (multi-tissue/sensory axis)"),
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_go_obo(obo_path: Path) -> Tuple[str, Dict[str, Set[str]], Set[str], Dict[str, str], Dict[str, str]]:
    """
    Parse go-basic.obo strictly following `is_a` and `relationship: part_of` edges ONLY.
    NEVER follows `regulates`, `positively_regulates`, or `negatively_regulates`.

    Returns:
      data_version, parents (child -> set of parent GO IDs), obsolete_ids, alt_to_main, term_names
    """
    data_version = "unknown"
    parents: Dict[str, Set[str]] = defaultdict(set)
    obsolete_ids: Set[str] = set()
    alt_to_main: Dict[str, str] = {}
    term_names: Dict[str, str] = {}

    cur_id: str | None = None
    cur_name = ""
    cur_is_obs = False
    cur_parents: List[str] = []
    cur_alts: List[str] = []
    in_term = False

    def flush():
        nonlocal cur_id, cur_name, cur_is_obs, cur_parents, cur_alts
        if cur_id is not None:
            term_names[cur_id] = cur_name
            if cur_is_obs:
                obsolete_ids.add(cur_id)
            else:
                for p in cur_parents:
                    parents[cur_id].add(p)
                for a in cur_alts:
                    alt_to_main[a] = cur_id
        cur_id = None
        cur_name = ""
        cur_is_obs = False
        cur_parents = []
        cur_alts = []

    with open(obo_path, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not in_term:
                if line.startswith("data-version:"):
                    data_version = line.split("data-version:", 1)[1].strip()
                elif line == "[Term]":
                    in_term = True
                continue

            if line == "[Term]":
                flush()
            elif line.startswith("[") and line.endswith("]"):
                flush()
                in_term = False
            elif line.startswith("id: "):
                cur_id = line[4:].strip()
            elif line.startswith("name: "):
                cur_name = line[6:].strip()
            elif line.startswith("alt_id: "):
                cur_alts.append(line[8:].strip())
            elif line == "is_obsolete: true":
                cur_is_obs = True
            elif line.startswith("is_a: "):
                # format: "is_a: GO:0008150 ! biological_process"
                target = line[6:].split("!", 1)[0].strip()
                if target.startswith("GO:"):
                    cur_parents.append(target)
            elif line.startswith("relationship: part_of "):
                # format: "relationship: part_of GO:0005623 ! cell"
                target = line[len("relationship: part_of "):].split("!", 1)[0].strip()
                if target.startswith("GO:"):
                    cur_parents.append(target)
            # Explicitly ignore regulates / negatively_regulates / positively_regulates / occurs_in / etc.

    if in_term:
        flush()

    return data_version, parents, obsolete_ids, alt_to_main, term_names


def get_ancestors_map(parents: Dict[str, Set[str]], terms: Set[str]) -> Dict[str, Set[str]]:
    """Compute inclusive ancestors (self + all is_a / part_of ancestors) with memoization/BFS."""
    cache: Dict[str, Set[str]] = {}
    for term in terms:
        if term in cache:
            continue
        visited: Set[str] = {term}
        q = deque([term])
        while q:
            node = q.popleft()
            for par in parents.get(node, ()):
                if par not in visited:
                    visited.add(par)
                    q.append(par)
        cache[term] = visited
    return cache


def extract_species_os(desc: str) -> str:
    if not desc:
        return "UNKNOWN"
    m = re.search(r"OS=([A-Za-z]+(?:\s+[A-Za-z0-9.\-]+)?)", desc)
    if m:
        # Remove trailing GN=/PE=/SV=/OX= if somehow captured
        sp = re.split(r"\s+(?:GN|PE|SV|OX)=", m.group(1))[0].strip()
        return sp
    return "UNKNOWN"


def is_non_metazoan(desc: str) -> bool:
    if not desc:
        return False
    if NON_METAZOAN_GENUS_RE.search(desc):
        return True
    for suf in NON_METAZOAN_ENTRY_SUFFIXES:
        if suf in desc:
            return True
    return False


def gsva_gaussian(
    X: np.ndarray,
    gene_index: Dict[str, int],
    gene_sets: Dict[str, List[str]],
    tau: float = 1.0,
    chunk_size: int = 1000,
    return_ecdf: bool = False,
) -> pd.DataFrame | Tuple[pd.DataFrame, np.ndarray]:
    """
    Exact Hanzelmann et al. (2013) GSVA:
      - kcdf = "Gaussian"
      - h_i = sd(x_i, ddof=1) / 4
      - F_ij = mean_k Phi((x_ij - x_ik) / h_i)
      - Rank F_ij within each sample j across ALL p genes
      - Symmetric rank weight l_ij = |(p + 1)/2 - r_ij|^tau (descending order: highest expr first)
      - Weighted KS random walk:
          ES+ = max(0, max(walk))
          ES- = -min(0, min(walk))
          mx.diff = True => ES = ES+ - ES- = max(0, max(walk)) + min(0, min(walk))
        so upregulated gene sets receive POSITIVE scores.
    """
    p, n = X.shape
    X = np.asarray(X, dtype=np.float64)

    # Step 1: Gaussian ECDF per gene across samples
    sd = np.std(X, axis=1, ddof=1)
    h = sd / 4.0
    F = np.empty((p, n), dtype=np.float64)
    for start in range(0, p, chunk_size):
        end = min(start + chunk_size, p)
        xc = X[start:end]  # (c, n)
        hc = h[start:end]  # (c,)
        nz = hc > 0.0
        Fc = np.full((end - start, n), 0.5, dtype=np.float64)
        if np.any(nz):
            diff = xc[nz, :, None] - xc[nz, None, :]  # (c_nz, n, n)
            diff /= hc[nz, None, None]
            Fc[nz] = ndtr(diff).mean(axis=2)
        F[start:end] = Fc

    # Step 2: Within-sample ranks & descending order across ALL p genes
    # rankdata(-F[:, j]): rank 1 = highest expression, rank p = lowest expression
    weights = np.empty((p, n), dtype=np.float64)
    orders = np.empty((p, n), dtype=np.int32)
    half_p = (p + 1.0) / 2.0
    for j in range(n):
        col = F[:, j]
        # Stable descending sort so highest expression comes first (position 0)
        order = np.argsort(-col, kind="mergesort")
        orders[:, j] = order
        ranks = stats.rankdata(-col, method="average")
        w = np.abs(half_p - ranks) ** tau
        weights[:, j] = w[order]  # weights already aligned with sorted order

    # Precompute inverse permutation: pos[g, j] = position of gene g in sample j's descending order
    # Even faster: for each gene set, create boolean mask in original space, gather by orders[:, j]
    pw_names = list(gene_sets.keys())
    scores = np.zeros((n, len(pw_names)), dtype=np.float64)

    for s_idx, pw in enumerate(pw_names):
        idxs = np.array([gene_index[g] for g in gene_sets[pw] if g in gene_index], dtype=np.int32)
        m = len(idxs)
        if m == 0 or m == p:
            scores[:, s_idx] = 0.0
            continue
        in_set = np.zeros(p, dtype=np.bool_)
        in_set[idxs] = True
        miss_step = 1.0 / (p - m)

        for j in range(n):
            ord_j = orders[:, j]
            hits = in_set[ord_j]
            hit_w = weights[:, j] * hits
            hit_sum = hit_w.sum()
            if hit_sum == 0.0:
                scores[j, s_idx] = 0.0
                continue
            step = np.where(hits, hit_w / hit_sum, -miss_step)
            walk = np.cumsum(step)
            es_pos = max(0.0, float(walk.max()))
            es_neg = -min(0.0, float(walk.min()))
            scores[j, s_idx] = es_pos - es_neg

    score_df = pd.DataFrame(scores, columns=pw_names)
    if return_ecdf:
        return score_df, F
    return score_df


def compute_mahalanobis(vec: np.ndarray, precision: np.ndarray) -> float:
    val = float(vec @ precision @ vec)
    return float(np.sqrt(max(0.0, val)))


def compute_arm_dynamics(
    gsva_df: pd.DataFrame,
    stages: List[Tuple[str, int]],
    arm_name: str,
    pw_cols: List[str],
    precision: np.ndarray,
    pooled_rms_noise: float,
    pooled_mean_noise: float,
    alt_anchor_idx: int | None = None,
    alt_anchor_label: str = "",
    missing_stage_skips: Set[Tuple[int, int]] | None = None,
) -> pd.DataFrame:
    """
    Compute cumulative displacement, unbiased cross-replicate dot-product estimator,
    Ledoit-Wolf shrinkage Mahalanobis distance, exact t0-inclusive noise bands,
    step-wise displacement, and step-SNR for an arm.
    """
    r1 = np.array([gsva_df.loc[f"{prefix}_rep1", pw_cols].values for prefix, _ in stages], dtype=np.float64)
    r2 = np.array([gsva_df.loc[f"{prefix}_rep2", pw_cols].values for prefix, _ in stages], dtype=np.float64)
    mu = 0.5 * (r1 + r2)
    # Replicate-mean error norm per condition: ||r1 - r2|| / 2
    eps = np.linalg.norm(r1 - r2, axis=1) / 2.0

    rows = []
    for k, (prefix, val) in enumerate(stages):
        # Primary anchor: k = 0
        diff_mu = mu[k] - mu[0]
        cum_eucl = float(np.linalg.norm(diff_mu))
        dot_val = float(np.dot(r1[k] - r1[0], r2[k] - r2[0]))
        cum_unbiased = float(np.sqrt(max(0.0, dot_val)))
        cum_mahal = compute_mahalanobis(diff_mu, precision)
        t0_noise_exact = float(np.sqrt(eps[k] ** 2 + eps[0] ** 2))
        t0_noise_pooled_rms = float(np.sqrt(2.0) * pooled_rms_noise)
        t0_noise_pooled_mean = float(np.sqrt(2.0) * pooled_mean_noise)

        row = {
            "arm": arm_name,
            "condition": prefix,
            "stage_num": val,
            "rep_noise_eps": eps[k],
            "cum_disp_eucl": cum_eucl,
            "cum_disp_unbiased_dot": cum_unbiased,
            "cum_disp_unbiased_raw_dot": dot_val,
            "cum_disp_lw_mahal": cum_mahal,
            "t0_noise_band_exact": t0_noise_exact,
            "t0_noise_band_pooled_rms": t0_noise_pooled_rms,
            "t0_noise_band_pooled_mean": t0_noise_pooled_mean,
            "cum_snr_exact": (cum_eucl / t0_noise_exact) if (k > 0 and t0_noise_exact > 0) else 0.0,
        }

        if k == 0:
            row["prev_condition"] = "NONE"
            row["step_dist_eucl"] = 0.0
            row["step_dist_unbiased_dot"] = 0.0
            row["step_dist_lw_mahal"] = 0.0
            row["step_noise_exact"] = 0.0
            row["step_snr"] = 0.0
            row["step_snr_pooled_rms"] = 0.0
            row["reliable_step"] = False
            if arm_name == "Reg":
                row["dt_hours"] = 0.0
                row["dt_log2"] = 0.0
                row["step_rate_per_log2h"] = 0.0
            else:
                row["skips_missing_stage"] = False
        else:
            prev_prefix, prev_val = stages[k - 1]
            step_mu = mu[k] - mu[k - 1]
            step_eucl = float(np.linalg.norm(step_mu))
            step_dot = float(np.dot(r1[k] - r1[k - 1], r2[k] - r2[k - 1]))
            step_unbiased = float(np.sqrt(max(0.0, step_dot)))
            step_mahal = compute_mahalanobis(step_mu, precision)
            step_noise = float(np.sqrt(eps[k] ** 2 + eps[k - 1] ** 2))
            step_snr = step_eucl / step_noise if step_noise > 0 else 0.0
            step_snr_pooled = step_eucl / t0_noise_pooled_rms if t0_noise_pooled_rms > 0 else 0.0

            row["prev_condition"] = prev_prefix
            row["step_dist_eucl"] = step_eucl
            row["step_dist_unbiased_dot"] = step_unbiased
            row["step_dist_lw_mahal"] = step_mahal
            row["step_noise_exact"] = step_noise
            row["step_snr"] = step_snr
            row["step_snr_pooled_rms"] = step_snr_pooled
            row["reliable_step"] = bool(step_snr > 2.0)

            if arm_name == "Reg":
                dt_h = float(val - prev_val)
                dt_l2 = float(np.log2(val + 2.0) - np.log2(prev_val + 2.0))
                row["dt_hours"] = dt_h
                row["dt_log2"] = dt_l2
                row["step_rate_per_log2h"] = step_eucl / dt_l2 if dt_l2 > 0 else 0.0
            else:
                skips = (prev_val, val) in (missing_stage_skips or set())
                row["skips_missing_stage"] = bool(skips)

        # Optional secondary anchor (e.g. Bud S3 sensitivity)
        if alt_anchor_idx is not None:
            a = alt_anchor_idx
            d_alt = mu[k] - mu[a]
            dot_alt = float(np.dot(r1[k] - r1[a], r2[k] - r2[a]))
            noise_alt = float(np.sqrt(eps[k] ** 2 + eps[a] ** 2))
            sfx = f"from_{alt_anchor_label}"
            row[f"cum_disp_eucl_{sfx}"] = float(np.linalg.norm(d_alt))
            row[f"cum_disp_unbiased_dot_{sfx}"] = float(np.sqrt(max(0.0, dot_alt)))
            row[f"cum_disp_lw_mahal_{sfx}"] = compute_mahalanobis(d_alt, precision)
            row[f"noise_band_exact_{sfx}"] = noise_alt

        # Also store condition mean GSVA scores for convenience
        for p_i, pw in enumerate(pw_cols):
            row[pw] = float(mu[k, p_i])

        rows.append(row)

    return pd.DataFrame(rows)


def safe_spearman(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    if np.std(a) == 0.0 or np.std(b) == 0.0:
        return 0.0, 1.0
    r, p = stats.spearmanr(a, b)
    if np.isnan(r) or np.isnan(p):
        return 0.0, 1.0
    return float(r), float(p)


def rep_consistent(r1_a: float, r2_a: float, r1_b: float, r2_b: float) -> bool:
    """True if both replicates move in the same direction with non-overlapping intervals."""
    return bool(min(r1_b, r2_b) > max(r1_a, r2_a) or max(r1_b, r2_b) < min(r1_a, r2_a))


def assert_no_nans(out_dir: Path) -> None:
    csv_files = sorted(out_dir.glob("*.csv"))
    for fp in csv_files:
        df = pd.read_csv(fp, keep_default_na=True)
        # Allow empty string in drop_reason? Check numeric and total NaNs
        # Replace NaN only when checking? Requirement: assert zero NaNs across all generated CSVs!
        n_nan = int(df.isna().sum().sum())
        if n_nan > 0:
            bad_cols = df.isna().sum()
            bad_cols = bad_cols[bad_cols > 0].to_dict()
            raise AssertionError(f"NaNs found in {fp.name}: {bad_cols}")
    print(f"[OK] Zero NaNs verified across {len(csv_files)} CSV files in {out_dir}")


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------
def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=" * 72)
    print("Hydra GSE127279 Plan v3 GSVA Pathway Dynamics Pipeline")
    print("=" * 72)

    # 1. Load & filter TPM
    tpm_raw = pd.read_csv(TPM_PATH, sep="\t", index_col=0)
    print(f"[1] Loaded TPM: {tpm_raw.shape[0]:,} genes x {tpm_raw.shape[1]} samples")
    assert tpm_raw.isna().sum().sum() == 0, "NaNs in raw TPM!"

    active_mask = (tpm_raw >= MIN_TPM).sum(axis=1) >= MIN_SAMPLES
    tpm = tpm_raw.loc[active_mask].copy()
    xlog = np.log2(tpm + 1.0)
    n_active = tpm.shape[0]
    print(f"    Active genes (TPM >= {MIN_TPM} in >= {MIN_SAMPLES} samples): {n_active:,}")

    sample_cols = list(tpm.columns)
    bud_cols = [c for c in sample_cols if c.startswith("Bud_RNA_")]
    reg_cols = [c for c in sample_cols if c.startswith("Reg_RNA_")]
    adult_cols = [c for c in sample_cols if c not in bud_cols and c not in reg_cols]
    tc_cols = bud_cols + reg_cols
    assert len(bud_cols) == 16 and len(reg_cols) == 14 and len(adult_cols) == 10, (
        f"Unexpected sample split: Bud={len(bud_cols)}, Reg={len(reg_cols)}, Adult={len(adult_cols)}"
    )

    # 2. Depth / Zero-Count QC
    meta = pd.read_csv(META_PATH)
    meta["norm_title"] = meta["Title"].str.replace("_RNA_", "_", regex=False)
    # Map TPM column -> normalized title
    norm_to_row = {r["norm_title"]: r for _, r in meta.iterrows()}

    qc_rows = []
    for col in sample_cols:
        norm_col = col.replace("_RNA_", "_")
        assert norm_col in norm_to_row, f"Missing metadata for {col} (norm={norm_col})"
        r = norm_to_row[norm_col]
        b1, b2 = [float(x) for x in str(r["sra:fastq_bytes"]).split(";")]
        fastq_mb_total = (b1 + b2) / 1e6
        fastq_r2_r1_ratio = b2 / b1 if b1 > 0 else 0.0
        vals = tpm[col].values
        arm = "Bud" if col in bud_cols else ("Reg" if col in reg_cols else "BodyMap")
        qc_rows.append(
            {
                "sample": col,
                "gsm": r["Sample"],
                "sra_run": r["sra:run_accession"],
                "arm": arm,
                "condition": re.sub(r"_rep[12]$", "", col),
                "rep": int(col[-1]),
                "fastq_mb_total": fastq_mb_total,
                "fastq_r2_r1_ratio": fastq_r2_r1_ratio,
                "exact_zeros": int((vals == 0.0).sum()),
                "genes_ge_1_tpm": int((vals >= 1.0).sum()),
                "q50": float(np.quantile(vals, 0.50)),
                "q75": float(np.quantile(vals, 0.75)),
                "q99": float(np.quantile(vals, 0.99)),
            }
        )
    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(OUT_DIR / "qc_depth_zeros.csv", index=False)

    reg_qc = qc_df[qc_df["arm"] == "Reg"]
    reg_rho, reg_p = stats.spearmanr(reg_qc["fastq_mb_total"], reg_qc["exact_zeros"])
    bud_qc = qc_df[qc_df["arm"] == "Bud"]
    bud_rho, bud_p = stats.spearmanr(bud_qc["fastq_mb_total"], bud_qc["exact_zeros"])

    # qsmooth check on RAW 17,438-gene matrix: within-condition replicate pairs & cross-condition locks
    conds_all = sorted(qc_df["condition"].unique())
    assert len(conds_all) == 20
    raw_sorted_by_sample = {c: np.sort(tpm_raw[c].values) for c in sample_cols}
    n_identical_sorted = 0
    max_sorted_diff_pairs = []
    for cond in conds_all:
        s1 = raw_sorted_by_sample[f"{cond}_rep1"]
        s2 = raw_sorted_by_sample[f"{cond}_rep2"]
        mdiff = float(np.max(np.abs(s1 - s2)))
        max_sorted_diff_pairs.append(mdiff)
        if np.allclose(s1, s2, atol=1e-9, rtol=1e-9):
            n_identical_sorted += 1

    cross_cond_identical_pairs: List[List[str]] = []
    for i in range(len(sample_cols)):
        sa = sample_cols[i]
        ca = re.sub(r"_rep[12]$", "", sa)
        for j in range(i + 1, len(sample_cols)):
            sb = sample_cols[j]
            cb = re.sub(r"_rep[12]$", "", sb)
            if ca == cb:
                continue
            if np.allclose(raw_sorted_by_sample[sa], raw_sorted_by_sample[sb], atol=1e-9, rtol=1e-9):
                cross_cond_identical_pairs.append([sa, sb])

    print(f"[2] Depth/Zero QC saved ({len(qc_df)} samples)")
    print(f"    Reg (n=14) Spearman(fastq_mb_total, exact_zeros): rho={reg_rho:.4f}, p={reg_p:.4g}")
    print(f"    Bud (n=16) Spearman(fastq_mb_total, exact_zeros): rho={bud_rho:.4f}, p={bud_p:.4g}")
    print(
        f"    Bud exact_zeros range: {bud_qc['exact_zeros'].min()}–{bud_qc['exact_zeros'].max()} "
        f"(Bud S1: {bud_qc[bud_qc['condition']=='Bud_RNA_Stage1']['exact_zeros'].tolist()})"
    )
    print(
        f"    qsmooth check (raw {tpm_raw.shape[0]:,} genes): {n_identical_sorted}/20 replicate pairs have identical sorted TPM distributions "
        f"(min max_abs_diff={min(max_sorted_diff_pairs):.4g}, median={np.median(max_sorted_diff_pairs):.4g})"
    )
    if cross_cond_identical_pairs:
        print(f"    qsmooth CROSS-condition identical pairs ({len(cross_cond_identical_pairs)}): {cross_cond_identical_pairs}")

    # 3. Load Blast2GO annotation (headerless 3-col TSV; strip .t\d+ and union GO terms)
    b2g = pd.read_csv(
        B2G_PATH,
        sep="\t",
        header=None,
        names=["tx", "go_id", "uniprot_desc"],
        dtype=str,
    )
    b2g["gene"] = b2g["tx"].str.replace(r"\.t\d+$", "", regex=True)

    # Aggregate GO terms (union across isoforms) and descriptions per gene
    gene_go_leaf: Dict[str, Set[str]] = defaultdict(set)
    gene_descs: Dict[str, List[str]] = defaultdict(list)
    for tx, go_id, desc, gene in zip(b2g["tx"], b2g["go_id"], b2g["uniprot_desc"], b2g["gene"]):
        if isinstance(go_id, str) and go_id.startswith("GO:"):
            gene_go_leaf[gene].add(go_id)
        if isinstance(desc, str) and desc.strip():
            d_clean = desc.strip()
            if d_clean not in gene_descs[gene]:
                gene_descs[gene].append(d_clean)

    gene_desc_primary: Dict[str, str] = {
        g: " | ".join(ds) for g, ds in gene_descs.items()
    }
    active_genes_set = set(tpm.index)
    annotated_active = active_genes_set & set(gene_go_leaf.keys())
    unannotated_active = sorted(active_genes_set - set(gene_go_leaf.keys()))
    print(
        f"[3] Blast2GO loaded: {len(annotated_active):,} annotated active genes, "
        f"{len(unannotated_active):,} unannotated active genes"
    )

    # 4. Broadened ComBat Leakage Audit
    non_bud_conds = [c for c, _ in REG_STAGES] + ADULT_TISSUES
    cond_means = {}
    for c in non_bud_conds:
        cond_means[c] = tpm[[f"{c}_rep1", f"{c}_rep2"]].mean(axis=1).values
    cond_mean_mat = np.column_stack([cond_means[c] for c in non_bud_conds])  # (n_active, 12)

    bud_vals = tpm[bud_cols].values
    bud_mean = bud_vals.mean(axis=1)
    bud_std = bud_vals.std(axis=1, ddof=1)
    bud_cv = np.where(bud_mean > 0, bud_std / bud_mean, np.inf)

    reg_0h_mean = cond_means["Reg_RNA_0hr"]
    bc_mean = cond_means["BodyColumn"]
    bz_mean = cond_means["BuddingZone"]

    src_idx = np.argmax(cond_mean_mat, axis=1)
    src_mean = cond_mean_mat[np.arange(n_active), src_idx]
    # Median across the remaining 11 non-Bud conditions (excluding src condition)
    non_src_mask = np.ones_like(cond_mean_mat, dtype=bool)
    non_src_mask[np.arange(n_active), src_idx] = False
    non_src_vals = cond_mean_mat[non_src_mask].reshape(n_active, len(non_bud_conds) - 1)
    median_non_src = np.median(non_src_vals, axis=1)

    cond_a = (bud_cv < 0.15) & (bud_mean > 5.0) & (np.maximum.reduce([reg_0h_mean, bc_mean, bz_mean]) < 1.0)
    cond_b = (src_mean > 20.0) & (median_non_src < 2.0) & (bud_mean > 1.0) & (bud_cv < 0.25)
    flagged_mask = cond_a | cond_b

    leak_rows = []
    for i in np.where(flagged_mask)[0]:
        gid = tpm.index[i]
        reasons = []
        if cond_a[i]:
            reasons.append("cond_a")
        if cond_b[i]:
            reasons.append("cond_b")
        leak_rows.append(
            {
                "gene_id": gid,
                "source_cond": non_bud_conds[src_idx[i]],
                "source_mean": float(src_mean[i]),
                "median_non_src_non_bud": float(median_non_src[i]),
                "bud_mean": float(bud_mean[i]),
                "bud_CV": float(bud_cv[i]),
                "reg_0h_mean": float(reg_0h_mean[i]),
                "bc_mean": float(bc_mean[i]),
                "bz_mean": float(bz_mean[i]),
                "reason": "+".join(reasons),
                "description": gene_desc_primary.get(gid, "UNANNOTATED"),
            }
        )
    leak_df = pd.DataFrame(leak_rows).sort_values(["reason", "bud_mean"], ascending=[True, False])
    leak_df.to_csv(OUT_DIR / "leakage_flagged_genes.csv", index=False)
    leak_genes_set = set(leak_df["gene_id"])
    print(
        f"[4] ComBat Leakage Audit: {len(leak_df)} flagged genes "
        f"(cond_a={int(cond_a.sum())}, cond_b={int(cond_b.sum())}, both={int((cond_a & cond_b).sum())})"
    )
    print("    Top 8 flagged by bud_mean:")
    for _, lr in leak_df.sort_values("bud_mean", ascending=False).head(8).iterrows():
        print(
            f"      {lr['gene_id']:22s} [{lr['reason']:13s}] src={lr['source_cond']}({lr['source_mean']:.1f}) "
            f"bud={lr['bud_mean']:.2f} CV={lr['bud_CV']:.3f} | {lr['description'][:65]}"
        )

    # 5. Parse go-basic.obo & propagate GO DAG (is_a + part_of ONLY)
    obo_md5 = md5_file(OBO_PATH)
    obo_version, parents, obsolete_ids, alt_to_main, term_names = parse_go_obo(OBO_PATH)
    print(
        f"[5] Parsed go-basic.obo: version={obo_version}, MD5={obo_md5}, "
        f"terms_with_parents={len(parents):,}, obsolete={len(obsolete_ids):,}, alt_ids={len(alt_to_main):,}"
    )

    # Collect all leaf GO IDs used by active genes, remap alt_ids, drop obsolete
    all_leaf_gos = set()
    n_obs_leaf_dropped = 0
    n_alt_remapped = 0
    gene_go_clean_leaf: Dict[str, Set[str]] = {}
    for g in annotated_active:
        cleaned = set()
        for go in gene_go_leaf[g]:
            if go in alt_to_main:
                go = alt_to_main[go]
                n_alt_remapped += 1
            if go in obsolete_ids:
                n_obs_leaf_dropped += 1
                continue
            cleaned.add(go)
            all_leaf_gos.add(go)
        gene_go_clean_leaf[g] = cleaned

    anc_map = get_ancestors_map(parents, all_leaf_gos)
    # Build inverted index: ancestor GO -> set of active annotated genes
    go_to_genes: Dict[str, Set[str]] = defaultdict(set)
    gene_go_prop: Dict[str, Set[str]] = {}
    for g, leaves in gene_go_clean_leaf.items():
        anc_all: Set[str] = set()
        for lf in leaves:
            anc_all.update(anc_map.get(lf, (lf,)))
        # Ensure zero obsolete terms leaked through
        anc_all -= obsolete_ids
        gene_go_prop[g] = anc_all
        for a in anc_all:
            go_to_genes[a].add(g)

    print(
        f"    GO propagation complete: alt_remapped={n_alt_remapped}, obs_leaf_dropped={n_obs_leaf_dropped}, "
        f"total_propagated_terms={len(go_to_genes):,}"
    )

    # Honest Wnt3 check post-propagation
    wnt3_id = "Sc4wPfr_399.g28064"
    wnt3_prop = gene_go_prop.get(wnt3_id, set())
    print(
        f"    Honest Wnt3 ({wnt3_id}) post-propagation check: "
        f"n_prop_GO={len(wnt3_prop)}, "
        f"in_GO:0060070(Wnt_canonical)={'GO:0060070' in wnt3_prop}, "
        f"in_GO:0016055(Wnt_signaling)={'GO:0016055' in wnt3_prop}, "
        f"in_GO:0009952(AP_patterning)={'GO:0009952' in wnt3_prop}"
    )
    # Check which Wnt-related GO terms Wnt3 actually carries
    wnt3_wnt_terms = sorted([t for t in wnt3_prop if "wnt" in term_names.get(t, "").lower()])
    print(f"    Wnt3 Wnt-named GO terms ({len(wnt3_wnt_terms)}): {[(t, term_names.get(t,'')) for t in wnt3_wnt_terms[:8]]}")

    # Build candidate GO gene sets with metazoan QC + manual exclusion
    raw_sets: Dict[str, Set[str]] = {}
    clean_sets: Dict[str, Set[str]] = {}
    audit_meta: Dict[str, Dict] = {}

    for pw_name, inc_go, exc_go, notes in CANDIDATE_PATHWAYS:
        assert inc_go not in obsolete_ids, f"Candidate GO {inc_go} is obsolete!"
        if exc_go is not None:
            assert exc_go not in obsolete_ids, f"Exclude GO {exc_go} is obsolete!"

        gset_raw = set(go_to_genes.get(inc_go, set()))
        if exc_go is not None:
            gset_raw -= go_to_genes.get(exc_go, set())

        raw_sets[pw_name] = gset_raw

        # Metazoan QC filter
        gset_met = set()
        n_non_met = 0
        for g in gset_raw:
            desc = gene_desc_primary.get(g, "")
            if is_non_metazoan(desc):
                n_non_met += 1
            else:
                gset_met.add(g)

        # Manual exclusion for Endopeptidase_inhib
        n_manual_excl = 0
        excluded_list = []
        if pw_name == "Endopeptidase_inhib":
            gset_final = set()
            for g in gset_met:
                desc = gene_desc_primary.get(g, "")
                if ENDOPEPTIDASE_INHIB_EXCL_RE.search(desc):
                    n_manual_excl += 1
                    excluded_list.append(g)
                else:
                    gset_final.add(g)
            print(f"    Endopeptidase_inhib manual excluded ({n_manual_excl}): {sorted(excluded_list)}")
        else:
            gset_final = gset_met

        clean_sets[pw_name] = gset_final
        go_label = f"{inc_go} \\ {exc_go}" if exc_go else inc_go
        audit_meta[pw_name] = {
            "go_id": go_label,
            "n_raw_prop": len(gset_raw),
            "n_non_metazoan_dropped": n_non_met,
            "n_manual_excluded": n_manual_excl,
            "n_genes": len(gset_final),
            "notes": notes,
        }

    # Check sizes and overlap coefficient <= 0.70 deduplication
    kept_status: Dict[str, Tuple[bool, str]] = {}
    for pw_name, _, _, _ in CANDIDATE_PATHWAYS:
        sz = len(clean_sets[pw_name])
        if sz < MIN_PATHWAY_SIZE:
            kept_status[pw_name] = (False, f"size<{MIN_PATHWAY_SIZE} (n={sz})")
        elif sz > MAX_PATHWAY_SIZE:
            kept_status[pw_name] = (False, f"size>{MAX_PATHWAY_SIZE} (n={sz})")
        else:
            kept_status[pw_name] = (True, "")

    # Check ERK_cascade & Stress_MAPK specifically against MAPK_cascade first
    mapk_set = clean_sets["MAPK_cascade"]
    for child_pw in ("ERK_cascade", "Stress_MAPK"):
        if kept_status[child_pw][0] and kept_status["MAPK_cascade"][0]:
            cs = clean_sets[child_pw]
            inter = len(cs & mapk_set)
            ov = inter / min(len(cs), len(mapk_set)) if min(len(cs), len(mapk_set)) > 0 else 0.0
            print(
                f"    Overlap check {child_pw} (n={len(cs)}) vs MAPK_cascade (n={len(mapk_set)}): "
                f"inter={inter}, overlap_coeff={ov:.3f}"
            )
            if ov > OVERLAP_COEFF_MAX:
                kept_status[child_pw] = (False, f"overlap>{OVERLAP_COEFF_MAX:.2f} with MAPK_cascade ({ov:.3f})")

    # General pairwise overlap check across remaining kept pathways (greedy: keep larger/broader parent)
    # Sort so parent/canonical definitions are kept ahead of narrower redundant children
    keep_order = [pw for pw, _, _, _ in CANDIDATE_PATHWAYS if kept_status[pw][0]]
    for i in range(len(keep_order)):
        p1 = keep_order[i]
        if not kept_status[p1][0]:
            continue
        for j in range(i + 1, len(keep_order)):
            p2 = keep_order[j]
            if not kept_status[p2][0]:
                continue
            s1, s2 = clean_sets[p1], clean_sets[p2]
            inter = len(s1 & s2)
            ov = inter / min(len(s1), len(s2))
            if ov > OVERLAP_COEFF_MAX:
                # Drop the smaller one
                drop_pw, ref_pw = (p2, p1) if len(s2) <= len(s1) else (p1, p2)
                kept_status[drop_pw] = (False, f"overlap>{OVERLAP_COEFF_MAX:.2f} with {ref_pw} ({ov:.3f})")
                print(f"    [DROP overlap] {drop_pw} vs {ref_pw}: inter={inter}, ov={ov:.3f}")

    kept_pathways = [pw for pw, _, _, _ in CANDIDATE_PATHWAYS if kept_status[pw][0]]
    dropped_pathways = [pw for pw, _, _, _ in CANDIDATE_PATHWAYS if not kept_status[pw][0]]
    print(f"    Kept pathways ({len(kept_pathways)}): {kept_pathways}")
    print(f"    Dropped pathways ({len(dropped_pathways)}): {[(p, kept_status[p][1]) for p in dropped_pathways]}")

    # Compute top 15 remaining OS= species across final kept sets
    final_union_genes: Set[str] = set()
    for pw in kept_pathways:
        final_union_genes.update(clean_sets[pw])
    sp_counter = Counter(extract_species_os(gene_desc_primary.get(g, "")) for g in final_union_genes)
    print("    Top 15 remaining OS= species across final kept pathway genes:")
    for sp, cnt in sp_counter.most_common(15):
        print(f"      {sp:30s}: {cnt}")

    # Flag any cross-set duplicate genes across kept pathways
    gene_to_pws: Dict[str, List[str]] = defaultdict(list)
    for pw in kept_pathways:
        for g in clean_sets[pw]:
            gene_to_pws[g].append(pw)
    cross_dups = {g: pws for g, pws in gene_to_pws.items() if len(pws) > 1}
    print(f"    Cross-set shared genes across kept pathways: {len(cross_dups)}")
    # Explicitly highlight MAPK_pos_reg vs MAPK_neg_reg overlaps and CHIO_HUMAN
    if "MAPK_pos_reg" in kept_pathways and "MAPK_neg_reg" in kept_pathways:
        mn_mp = sorted(clean_sets["MAPK_pos_reg"] & clean_sets["MAPK_neg_reg"])
        print(f"    MAPK_pos_reg ∩ MAPK_neg_reg ({len(mn_mp)}):")
        for g in mn_mp:
            print(f"      {g}: {gene_desc_primary.get(g, '')[:80]}")
    for g, pws in sorted(cross_dups.items()):
        d = gene_desc_primary.get(g, "")
        if "CHIO_HUMAN" in d:
            print(f"    [CHIO_HUMAN flag] {g} in {pws}: {d[:80]}")

    # Build pathway_overlap_matrix.csv (both overlap coeff & Jaccard for all kept pathways)
    ov_rows = []
    for p1 in kept_pathways:
        s1 = clean_sets[p1]
        for p2 in kept_pathways:
            s2 = clean_sets[p2]
            inter = len(s1 & s2)
            union = len(s1 | s2)
            ov = inter / min(len(s1), len(s2)) if min(len(s1), len(s2)) > 0 else 0.0
            jacc = inter / union if union > 0 else 0.0
            ov_rows.append(
                {
                    "pathway_a": p1,
                    "pathway_b": p2,
                    "size_a": len(s1),
                    "size_b": len(s2),
                    "intersection": inter,
                    "union": union,
                    "overlap_coeff": ov,
                    "jaccard": jacc,
                }
            )
    pd.DataFrame(ov_rows).to_csv(OUT_DIR / "pathway_overlap_matrix.csv", index=False)

    # Save pathway_membership_v3.csv (all kept pathway genes + also mark dropped? Save kept cleanly with pathway_status)
    mem_rows = []
    for pw, _, _, _ in CANDIDATE_PATHWAYS:
        is_kept = kept_status[pw][0]
        for g in sorted(clean_sets[pw]):
            desc = gene_desc_primary.get(g, "")
            mem_rows.append(
                {
                    "pathway": pw,
                    "kept_for_gsva": bool(is_kept),
                    "gene_id": g,
                    "is_leak_flagged": bool(g in leak_genes_set),
                    "n_kept_pathways_containing": len(gene_to_pws.get(g, [])),
                    "species_os": extract_species_os(desc),
                    "description": desc,
                }
            )
    pd.DataFrame(mem_rows).to_csv(OUT_DIR / "pathway_membership_v3.csv", index=False)

    # Compute top-5 dynamic genes per pathway (highest variance across 30 Bud+Reg samples in log2(TPM+1))
    tc_var = xlog[tc_cols].var(axis=1, ddof=1)
    audit_rows = []
    for pw, _, _, _ in CANDIDATE_PATHWAYS:
        m = audit_meta[pw]
        gset = clean_sets[pw]
        n_leak = len(gset & leak_genes_set)
        pct_leak = (100.0 * n_leak / len(gset)) if len(gset) > 0 else 0.0
        top5 = []
        if len(gset) > 0:
            sub_v = tc_var.loc[sorted(gset)].sort_values(ascending=False).head(5)
            for gid in sub_v.index:
                d_short = gene_desc_primary.get(gid, "").split(" OS=")[0][:35]
                top5.append(f"{gid}({d_short})")
        is_kept, drop_reason = kept_status[pw]
        audit_rows.append(
            {
                "pathway": pw,
                "go_id": m["go_id"],
                "n_raw_prop": m["n_raw_prop"],
                "n_non_metazoan_dropped": m["n_non_metazoan_dropped"],
                "n_manual_excluded": m["n_manual_excluded"],
                "n_genes": m["n_genes"],
                "n_leak_flagged": n_leak,
                "pct_leak_flagged": round(pct_leak, 2),
                "kept_for_gsva": bool(is_kept),
                "drop_reason": drop_reason if drop_reason else "NONE",
                "notes": m["notes"],
                "top5_dynamic_genes": "; ".join(top5) if top5 else "NONE",
            }
        )
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(OUT_DIR / "pathway_audit_summary.csv", index=False)

    # 6. Run exact Hanzelmann et al. (2013) GSVA
    print(f"[6] Running exact Gaussian GSVA on {len(kept_pathways)} pathways across ALL {n_active:,} active genes...")
    kept_sets_sorted = {pw: sorted(clean_sets[pw]) for pw in kept_pathways}
    gene_index_all = {g: i for i, g in enumerate(xlog.index)}

    # Primary: Pooled 40 samples (also capture Gaussian ECDF F for leading-edge audit)
    gsva_pooled, F_pooled_arr = gsva_gaussian(
        xlog.values, gene_index_all, kept_sets_sorted, tau=1.0, return_ecdf=True
    )
    gsva_pooled.index = sample_cols
    gsva_pooled.index.name = "sample"
    gsva_pooled.to_csv(OUT_DIR / "gsva_pooled.csv")
    F_pooled_df = pd.DataFrame(F_pooled_arr, index=xlog.index, columns=sample_cols)
    print(f"    gsva_pooled.csv written: {gsva_pooled.shape}, range=[{gsva_pooled.values.min():.3f}, {gsva_pooled.values.max():.3f}]")

    # Sign verification on key pathways (Hypostome / Reg48 vs Reg0)
    for spw in ["AP_patterning", "Wnt_canonical", "K_ion_transport"]:
        if spw in gsva_pooled.columns:
            reg0 = gsva_pooled.loc[["Reg_RNA_0hr_rep1", "Reg_RNA_0hr_rep2"], spw].mean()
            reg48 = gsva_pooled.loc[["Reg_RNA_48hr_rep1", "Reg_RNA_48hr_rep2"], spw].mean()
            hyp = gsva_pooled.loc[["Hypostome_rep1", "Hypostome_rep2"], spw].mean()
            bc = gsva_pooled.loc[["BodyColumn_rep1", "BodyColumn_rep2"], spw].mean()
            print(
                f"    Sign check [{spw}]: Reg0={reg0:+.3f}, Reg48={reg48:+.3f}, "
                f"Hypostome={hyp:+.3f}, BodyColumn={bc:+.3f}"
            )

    # Sensitivity A: Arm-separate (Reg n=14 alone, Bud n=16 alone)
    gsva_reg_sep = gsva_gaussian(xlog[reg_cols].values, gene_index_all, kept_sets_sorted, tau=1.0)
    gsva_reg_sep.index = reg_cols
    gsva_bud_sep = gsva_gaussian(xlog[bud_cols].values, gene_index_all, kept_sets_sorted, tau=1.0)
    gsva_bud_sep.index = bud_cols
    gsva_arm_sep = pd.concat([gsva_bud_sep, gsva_reg_sep], axis=0)
    gsva_arm_sep.index.name = "sample"
    gsva_arm_sep.to_csv(OUT_DIR / "gsva_arm_separate.csv")
    print(f"    gsva_arm_separate.csv written: {gsva_arm_sep.shape}")

    # Sensitivity B: Pooled-40 with flagged leaked genes removed from sets & background
    clean_bg_genes = [g for g in xlog.index if g not in leak_genes_set]
    gene_index_noleak = {g: i for i, g in enumerate(clean_bg_genes)}
    sets_noleak = {pw: sorted(clean_sets[pw] - leak_genes_set) for pw in kept_pathways}
    gsva_leak_masked = gsva_gaussian(
        xlog.loc[clean_bg_genes].values, gene_index_noleak, sets_noleak, tau=1.0
    )
    gsva_leak_masked.index = sample_cols
    gsva_leak_masked.index.name = "sample"
    gsva_leak_masked.to_csv(OUT_DIR / "gsva_leak_masked.csv")
    print(f"    gsva_leak_masked.csv written: {gsva_leak_masked.shape} (bg={len(clean_bg_genes):,} genes)")

    # 7. Ledoit-Wolf shrinkage covariance on within-condition replicate residuals (15 TC pairs)
    tc_conds = [c for c, _ in BUD_STAGES] + [c for c, _ in REG_STAGES]
    residuals = []
    eps_list = []
    for c in tc_conds:
        v1 = gsva_pooled.loc[f"{c}_rep1", kept_pathways].values.astype(np.float64)
        v2 = gsva_pooled.loc[f"{c}_rep2", kept_pathways].values.astype(np.float64)
        # (r1 - r2) / sqrt(2) has covariance Sigma (same as mu_t - mu_t0!)
        residuals.append((v1 - v2) / np.sqrt(2.0))
        eps_list.append(float(np.linalg.norm(v1 - v2) / 2.0))
    residuals_mat = np.vstack(residuals)  # (15, m)
    eps_arr = np.array(eps_list, dtype=np.float64)
    pooled_rms_noise = float(np.sqrt(np.mean(eps_arr ** 2)))
    pooled_mean_noise = float(np.mean(eps_arr))

    lw = LedoitWolf(assume_centered=True).fit(residuals_mat)
    lw_cov = lw.covariance_
    lw_prec = lw.precision_
    lw_shrinkage = float(lw.shrinkage_)
    lw_cond = float(np.linalg.cond(lw_cov))
    print(
        f"[7] Ledoit-Wolf noise covariance (15 TC pairs x {len(kept_pathways)} pathways): "
        f"shrinkage={lw_shrinkage:.4f}, cond(S)={lw_cond:.2f}, "
        f"pooled_rms_eps={pooled_rms_noise:.4f}, pooled_mean_eps={pooled_mean_noise:.4f}"
    )

    # Dynamics for Reg & Bud
    dyn_reg = compute_arm_dynamics(
        gsva_pooled,
        REG_STAGES,
        "Reg",
        kept_pathways,
        lw_prec,
        pooled_rms_noise,
        pooled_mean_noise,
    )
    dyn_reg.to_csv(OUT_DIR / "dynamics_reg.csv", index=False)

    dyn_bud = compute_arm_dynamics(
        gsva_pooled,
        BUD_STAGES,
        "Bud",
        kept_pathways,
        lw_prec,
        pooled_rms_noise,
        pooled_mean_noise,
        alt_anchor_idx=1,
        alt_anchor_label="s3",
        missing_stage_skips={(1, 3), (8, 10)},
    )
    dyn_bud.to_csv(OUT_DIR / "dynamics_bud.csv", index=False)

    print(f"    dynamics_reg.csv: {dyn_reg.shape}, reliable_steps={int(dyn_reg['reliable_step'].sum())}/{len(dyn_reg)-1}")
    print(f"    dynamics_bud.csv: {dyn_bud.shape}, reliable_steps={int(dyn_bud['reliable_step'].sum())}/{len(dyn_bud)-1}")

    # Reg exact_zeros correlation with cum_disp and individual pathways (QC check)
    reg_cond_zeros = np.array(
        [reg_qc[reg_qc["condition"] == c]["exact_zeros"].mean() for c, _ in REG_STAGES]
    )
    r_cd_z, p_cd_z = stats.spearmanr(dyn_reg["cum_disp_eucl"].values, reg_cond_zeros)
    print(f"    QC Spearman(Reg cum_disp_eucl, mean exact_zeros): rho={r_cd_z:.4f}, p={p_cd_z:.4g}")
    for pw in kept_pathways:
        rp, pp = stats.spearmanr(dyn_reg[pw].values, reg_cond_zeros)
        if abs(rp) >= 0.70:
            print(f"      [depth-corr] Reg {pw:20s} vs exact_zeros: rho={rp:+.3f}, p={pp:.4g}")

    # Cross-arm nearest-stage distance (Reg vs Bud in pooled GSVA space)
    reg_r1 = np.array([gsva_pooled.loc[f"{c}_rep1", kept_pathways].values for c, _ in REG_STAGES])
    reg_r2 = np.array([gsva_pooled.loc[f"{c}_rep2", kept_pathways].values for c, _ in REG_STAGES])
    reg_mu = 0.5 * (reg_r1 + reg_r2)

    bud_r1 = np.array([gsva_pooled.loc[f"{c}_rep1", kept_pathways].values for c, _ in BUD_STAGES])
    bud_r2 = np.array([gsva_pooled.loc[f"{c}_rep2", kept_pathways].values for c, _ in BUD_STAGES])
    bud_mu = 0.5 * (bud_r1 + bud_r2)

    cross_rows = []
    for ri, (rc, rnum) in enumerate(REG_STAGES):
        eucls, unbs, mahs = [], [], []
        for bi, (bc, bnum) in enumerate(BUD_STAGES):
            d = reg_mu[ri] - bud_mu[bi]
            eucl = float(np.linalg.norm(d))
            dot_v = float(np.dot(reg_r1[ri] - bud_r1[bi], reg_r2[ri] - bud_r2[bi]))
            unb = float(np.sqrt(max(0.0, dot_v)))
            mah = compute_mahalanobis(d, lw_prec)
            eucls.append(eucl)
            unbs.append(unb)
            mahs.append(mah)
        i_e = int(np.argmin(eucls))
        i_u = int(np.argmin(unbs))
        i_m = int(np.argmin(mahs))
        for bi, (bc, bnum) in enumerate(BUD_STAGES):
            cross_rows.append(
                {
                    "reg_condition": rc,
                    "reg_hour": rnum,
                    "bud_condition": bc,
                    "bud_stage": bnum,
                    "eucl_dist": eucls[bi],
                    "unbiased_dot_dist": unbs[bi],
                    "lw_mahal_dist": mahs[bi],
                    "is_nearest_eucl": bool(bi == i_e),
                    "is_nearest_unbiased": bool(bi == i_u),
                    "is_nearest_lw_mahal": bool(bi == i_m),
                }
            )
    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(OUT_DIR / "cross_arm_distance.csv", index=False)
    print("    Cross-arm nearest Bud stage (unbiased dot / LW Mahalanobis):")
    for rc, rnum in REG_STAGES:
        sub = cross_df[cross_df["reg_condition"] == rc]
        nu = sub[sub["is_nearest_unbiased"]].iloc[0]
        nm = sub[sub["is_nearest_lw_mahal"]].iloc[0]
        print(
            f"      {rc:14s}: nearest_unbiased={nu['bud_condition']}({nu['unbiased_dot_dist']:.3f}), "
            f"nearest_mahal={nm['bud_condition']}({nm['lw_mahal_dist']:.3f})"
        )

    # Sensitivity summary table
    sens_rows = []
    bud_s3_cols = [f"{c}_rep{r}" for c, st in BUD_STAGES if st >= 3 for r in (1, 2)]
    for pw in kept_pathways:
        pr_arm_reg, _ = stats.pearsonr(gsva_pooled.loc[reg_cols, pw], gsva_arm_sep.loc[reg_cols, pw])
        pr_arm_bud, _ = stats.pearsonr(gsva_pooled.loc[bud_cols, pw], gsva_arm_sep.loc[bud_cols, pw])
        pr_lm_reg, _ = stats.pearsonr(gsva_pooled.loc[reg_cols, pw], gsva_leak_masked.loc[reg_cols, pw])
        pr_lm_bud, _ = stats.pearsonr(gsva_pooled.loc[bud_cols, pw], gsva_leak_masked.loc[bud_cols, pw])

        max_d_arm_reg = float(np.max(np.abs(gsva_pooled.loc[reg_cols, pw] - gsva_arm_sep.loc[reg_cols, pw])))
        max_d_arm_bud = float(np.max(np.abs(gsva_pooled.loc[bud_cols, pw] - gsva_arm_sep.loc[bud_cols, pw])))
        max_d_leak_bud = float(np.max(np.abs(gsva_pooled.loc[bud_cols, pw] - gsva_leak_masked.loc[bud_cols, pw])))

        bud_s1_s10_means = [gsva_pooled.loc[[f"{c}_rep1", f"{c}_rep2"], pw].mean() for c, _ in BUD_STAGES]
        bud_s3_s10_means = [gsva_pooled.loc[[f"{c}_rep1", f"{c}_rep2"], pw].mean() for c, st in BUD_STAGES if st >= 3]
        span_s1 = float(max(bud_s1_s10_means) - min(bud_s1_s10_means))
        span_s3 = float(max(bud_s3_s10_means) - min(bud_s3_s10_means))

        n_leak_pw = len(clean_sets[pw] & leak_genes_set)
        pct_leak_pw = 100.0 * n_leak_pw / len(clean_sets[pw])
        reg_pw_rho, reg_pw_p = stats.spearmanr(dyn_reg[pw].values, reg_cond_zeros)

        sens_rows.append(
            {
                "pathway": pw,
                "corr_pooled_vs_arm_reg": pr_arm_reg,
                "corr_pooled_vs_arm_bud": pr_arm_bud,
                "corr_pooled_vs_leak_masked_reg": pr_lm_reg,
                "corr_pooled_vs_leak_masked_bud": pr_lm_bud,
                "max_abs_delta_arm_reg": max_d_arm_reg,
                "max_abs_delta_arm_bud": max_d_arm_bud,
                "max_abs_delta_leak_bud": max_d_leak_bud,
                "pct_leak_flagged": round(pct_leak_pw, 2),
                "bud_s1_s10_span": span_s1,
                "bud_s3_s10_span": span_s3,
                "reg_spearman_vs_exact_zeros": reg_pw_rho,
                "reg_spearman_vs_exact_zeros_p": reg_pw_p,
            }
        )
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(OUT_DIR / "sensitivity_summary.csv", index=False)

    # PCA strictly on 30 Bud+Reg samples (centered, unstandardized GSVA scores on common [-1, 1] scale)
    pca_input_tc = gsva_pooled.loc[tc_cols, kept_pathways].values
    n_pcs = min(3, len(kept_pathways))
    pca = PCA(n_components=n_pcs)
    pcs_tc = pca.fit_transform(pca_input_tc)
    var_exp = (pca.explained_variance_ratio_ * 100.0).tolist()

    pca_rows = []
    for i, col in enumerate(tc_cols):
        arm = "Bud" if col in bud_cols else "Reg"
        cond = re.sub(r"_rep[12]$", "", col)
        stage_num = int(re.search(r"(\d+)(?:hr)?$", cond).group(1))
        pca_rows.append(
            {
                "sample": col,
                "arm": arm,
                "condition": cond,
                "stage_num": stage_num,
                "rep": int(col[-1]),
                "PC1": float(pcs_tc[i, 0]),
                "PC2": float(pcs_tc[i, 1]),
                "PC3": float(pcs_tc[i, 2]) if n_pcs >= 3 else 0.0,
                "PC1_var_pct": var_exp[0],
                "PC2_var_pct": var_exp[1],
                "PC3_var_pct": var_exp[2] if n_pcs >= 3 else 0.0,
            }
        )
    pd.DataFrame(pca_rows).to_csv(OUT_DIR / "pca_bud_reg.csv", index=False)

    load_df = pd.DataFrame(
        pca.components_.T,
        index=kept_pathways,
        columns=[f"PC{i+1}" for i in range(n_pcs)],
    )
    load_df.index.name = "pathway"
    load_df.to_csv(OUT_DIR / "pca_loadings.csv")

    # Project 10 adult body-map samples separately (clearly marked cross-batch)
    pcs_adult = pca.transform(gsva_pooled.loc[adult_cols, kept_pathways].values)
    adult_rows = []
    for i, col in enumerate(adult_cols):
        tissue = re.sub(r"_rep[12]$", "", col)
        rec = {
            "sample": col,
            "tissue": tissue,
            "rep": int(col[-1]),
            "batch_note": "cross_batch_adult_body_map",
            "proj_PC1": float(pcs_adult[i, 0]),
            "proj_PC2": float(pcs_adult[i, 1]),
            "proj_PC3": float(pcs_adult[i, 2]) if n_pcs >= 3 else 0.0,
        }
        for pw in kept_pathways:
            rec[pw] = float(gsva_pooled.loc[col, pw])
        adult_rows.append(rec)
    pd.DataFrame(adult_rows).to_csv(OUT_DIR / "adult_ref_panel.csv", index=False)
    print(
        f"    PCA (30 Bud+Reg samples, centered GSVA): "
        f"PC1={var_exp[0]:.2f}%, PC2={var_exp[1]:.2f}%, PC3={var_exp[2]:.2f}%"
    )

    # 8. Verified Single-Marker Sanity Panel
    marker_specs = [
        ("c-Fos", "Sc4wPfr_677.g23720", "Immediate-early AP-1 transcription factor"),
        ("Jun/AP-1", "Sc4wPfr_119.1.g1450", "Immediate-early AP-1 transcription factor"),
        ("Wnt3", "Sc4wPfr_399.g28064", "Head organizer Wnt ligand"),
        ("Wnt1_a", "Sc4wPfr_68.g2322", "Wnt-1 paralog a"),
        ("Wnt1_b", "Sc4wPfr_804.g24094", "Wnt-1 paralog b"),
        ("Wnt2b_WNT2B_CHICK", "Sc4wPfr_1214.g29750", "Blast2GO WNT2B_CHICK; do NOT label as HyWnt2"),
        ("Brachyury", "Sc4wPfr_489.2.g16698", "Head/hypostome transcription factor (HyBra1)"),
        ("ARX", "Sc4wPfr_1357.1.g3222", "Homeobox ARX"),
        ("DUSP7", "Sc4wPfr_126.1.g22585", "Dual specificity phosphatase 7 (MAPK neg reg)"),
        ("DUSP16", "Sc4wPfr_1269.g30700", "Dual specificity phosphatase 16 (MAPK neg reg)"),
        ("DUSP10", "Sc4wPfr_1177.g14239", "Dual specificity phosphatase 10 (Blast2GO lookup)"),
        ("DUSP22_a", "Sc4wPfr_181.g16641", "Dual specificity phosphatase 22 paralog a (Blast2GO lookup)"),
        ("DUSP22_b", "Sc4wPfr_181.g16642", "Dual specificity phosphatase 22 paralog b (Blast2GO lookup)"),
        ("Kunitz_KCP4", "Sc4wPfr_20.g15630", "BPTI Kunitz domain-containing 4"),
        ("Antistasin", "Sc4wPfr_758.g3710", "Hydra vulgaris Antistasin"),
        ("BAX", "Sc4wPfr_670.1.g22785", "Apoptosis regulator BAX"),
        ("CASP7", "Sc4wPfr_952.1.g9530", "Caspase-7 (verified g9530)"),
        ("CASP8", "Sc4wPfr_1213.g1099", "Caspase-8 (verified g1099)"),
        ("KS1", "Sc4wPfr_661.g19812", "Hydra vulgaris KS1 head-specific gene"),
    ]

    print("[8] Verified single-marker sanity panel:")
    marker_rows = []
    for m_name, gid, note in marker_specs:
        assert gid in tpm_raw.index, f"Marker {m_name} ({gid}) missing from TPM!"
        in_active = gid in tpm.index
        in_leak = gid in leak_genes_set
        ann = gene_desc_primary.get(gid, "UNANNOTATED")
        print(f"    {m_name:20s} {gid:22s} active={str(in_active):5s} leak={str(in_leak):5s} | {ann[:60]}")
        for col in sample_cols:
            arm = "Bud" if col in bud_cols else ("Reg" if col in reg_cols else "BodyMap")
            val_tpm = float(tpm_raw.loc[gid, col])
            marker_rows.append(
                {
                    "marker_name": m_name,
                    "gene_id": gid,
                    "annotation": ann,
                    "is_active": bool(in_active),
                    "is_leak_flagged": bool(in_leak),
                    "note": note,
                    "sample": col,
                    "arm": arm,
                    "condition": re.sub(r"_rep[12]$", "", col),
                    "rep": int(col[-1]),
                    "TPM": val_tpm,
                    "log2_TPM_p1": float(np.log2(val_tpm + 1.0)),
                }
            )
    pd.DataFrame(marker_rows).to_csv(OUT_DIR / "marker_panel_data.csv", index=False)

    # 9. Unannotated TRG Track (unsupervised top 200 by variance across 30 TC samples)
    unannot_clean = [g for g in unannotated_active if g not in leak_genes_set]
    unannot_var = xlog.loc[unannot_clean, tc_cols].var(axis=1, ddof=1)
    top200_trg = unannot_var.sort_values(ascending=False).head(200).index.tolist()
    X_trg_tc = xlog.loc[top200_trg, tc_cols].values.T  # (30, 200)
    pca_trg = PCA(n_components=2)
    pcs_trg = pca_trg.fit_transform(X_trg_tc)
    trg_var_exp = (pca_trg.explained_variance_ratio_ * 100.0).tolist()
    trg_pc_df = pd.DataFrame(pcs_trg, index=tc_cols, columns=["PC1", "PC2"])

    trg_rows = []
    for arm_name, stages in [("Reg", REG_STAGES), ("Bud", BUD_STAGES)]:
        # Compute displacement & step-SNR in full 200-gene log2(TPM+1) space (and save PC1/PC2 means)
        r1 = np.array([xlog.loc[top200_trg, f"{c}_rep1"].values for c, _ in stages])
        r2 = np.array([xlog.loc[top200_trg, f"{c}_rep2"].values for c, _ in stages])
        mu = 0.5 * (r1 + r2)
        eps = np.linalg.norm(r1 - r2, axis=1) / 2.0

        pc1_m = [float(trg_pc_df.loc[[f"{c}_rep1", f"{c}_rep2"], "PC1"].mean()) for c, _ in stages]
        pc2_m = [float(trg_pc_df.loc[[f"{c}_rep1", f"{c}_rep2"], "PC2"].mean()) for c, _ in stages]

        for k, (c, st) in enumerate(stages):
            d0 = mu[k] - mu[0]
            dot0 = float(np.dot(r1[k] - r1[0], r2[k] - r2[0]))
            noise0 = float(np.sqrt(eps[k] ** 2 + eps[0] ** 2))
            if k == 0:
                step_d = 0.0
                step_n = 0.0
                step_snr = 0.0
                rel = False
            else:
                step_d = float(np.linalg.norm(mu[k] - mu[k - 1]))
                step_n = float(np.sqrt(eps[k] ** 2 + eps[k - 1] ** 2))
                step_snr = step_d / step_n if step_n > 0 else 0.0
                rel = bool(step_snr > 2.0)
            trg_rows.append(
                {
                    "arm": arm_name,
                    "condition": c,
                    "stage_num": st,
                    "n_trg_pool": len(unannot_clean),
                    "n_trg_top_var": len(top200_trg),
                    "PC1": pc1_m[k],
                    "PC2": pc2_m[k],
                    "PC1_var_pct": trg_var_exp[0],
                    "PC2_var_pct": trg_var_exp[1],
                    "cum_disp_eucl": float(np.linalg.norm(d0)),
                    "cum_disp_unbiased_dot": float(np.sqrt(max(0.0, dot0))),
                    "t0_noise_band_exact": noise0,
                    "step_dist_eucl": step_d,
                    "step_noise_exact": step_n,
                    "step_snr": step_snr,
                    "reliable_step": rel,
                }
            )
    pd.DataFrame(trg_rows).to_csv(OUT_DIR / "unannot_trg_track.csv", index=False)
    print(
        f"[9] Unannotated TRG track: pool={len(unannot_clean):,}, top200 PC1={trg_var_exp[0]:.2f}%, "
        f"PC2={trg_var_exp[1]:.2f}%"
    )

    # 9b. Explicitly labeled Bud S6 / S7 swap-corrected & drop sensitivity checks (in-memory only)
    def run_swap_mode(
        mode_name: str,
        label_swap: Dict[str, str] | None = None,
        drop_stages: Set[int] | None = None,
    ) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict]:
        g_df = gsva_pooled.copy()
        x_df = xlog.copy()
        if label_swap:
            g_df = g_df.rename(index=label_swap)
            x_df = x_df.rename(columns=label_swap)

        if drop_stages:
            bud_st = [(c, st) for c, st in BUD_STAGES if st not in drop_stages]
            skips = {(1, 3), (5, 8), (8, 10)}
        else:
            bud_st = list(BUD_STAGES)
            skips = {(1, 3), (8, 10)}

        mode_tc_conds = [c for c, _ in bud_st] + [c for c, _ in REG_STAGES]
        res_m = []
        eps_m = []
        for c in mode_tc_conds:
            v1 = g_df.loc[f"{c}_rep1", kept_pathways].values.astype(np.float64)
            v2 = g_df.loc[f"{c}_rep2", kept_pathways].values.astype(np.float64)
            res_m.append((v1 - v2) / np.sqrt(2.0))
            eps_m.append(float(np.linalg.norm(v1 - v2) / 2.0))
        eps_m_arr = np.array(eps_m, dtype=np.float64)
        p_rms = float(np.sqrt(np.mean(eps_m_arr ** 2)))
        p_mean = float(np.mean(eps_m_arr))

        lw_m = LedoitWolf(assume_centered=True).fit(np.vstack(res_m))
        lw_sh = float(lw_m.shrinkage_)
        lw_cd = float(np.linalg.cond(lw_m.covariance_))
        lw_pr = lw_m.precision_

        d_bud = compute_arm_dynamics(
            g_df, bud_st, "Bud", kept_pathways, lw_pr, p_rms, p_mean,
            alt_anchor_idx=1, alt_anchor_label="s3", missing_stage_skips=skips,
        )

        # Cross-arm Reg vs Bud distances
        rr1 = np.array([g_df.loc[f"{c}_rep1", kept_pathways].values for c, _ in REG_STAGES])
        rr2 = np.array([g_df.loc[f"{c}_rep2", kept_pathways].values for c, _ in REG_STAGES])
        rmu = 0.5 * (rr1 + rr2)
        br1 = np.array([g_df.loc[f"{c}_rep1", kept_pathways].values for c, _ in bud_st])
        br2 = np.array([g_df.loc[f"{c}_rep2", kept_pathways].values for c, _ in bud_st])
        bmu = 0.5 * (br1 + br2)
        c_rows = []
        for ri, (rc, rnum) in enumerate(REG_STAGES):
            eucls, unbs, mahs = [], [], []
            for bi, (bc, bnum) in enumerate(bud_st):
                d = rmu[ri] - bmu[bi]
                eucls.append(float(np.linalg.norm(d)))
                dv = float(np.dot(rr1[ri] - br1[bi], rr2[ri] - br2[bi]))
                unbs.append(float(np.sqrt(max(0.0, dv))))
                mahs.append(compute_mahalanobis(d, lw_pr))
            ie, iu, im = int(np.argmin(eucls)), int(np.argmin(unbs)), int(np.argmin(mahs))
            for bi, (bc, bnum) in enumerate(bud_st):
                c_rows.append(
                    {
                        "reg_condition": rc,
                        "reg_hour": rnum,
                        "bud_condition": bc,
                        "bud_stage": bnum,
                        "eucl_dist": eucls[bi],
                        "unbiased_dot_dist": unbs[bi],
                        "lw_mahal_dist": mahs[bi],
                        "is_nearest_eucl": bool(bi == ie),
                        "is_nearest_unbiased": bool(bi == iu),
                        "is_nearest_lw_mahal": bool(bi == im),
                    }
                )
        c_df = pd.DataFrame(c_rows)

        # TRG track under this mode (same top200_trg; invariant to column permutation in full 30 TC)
        t_rows = []
        for a_name, st_list in [("Reg", REG_STAGES), ("Bud", bud_st)]:
            tr1 = np.array([x_df.loc[top200_trg, f"{c}_rep1"].values for c, _ in st_list])
            tr2 = np.array([x_df.loc[top200_trg, f"{c}_rep2"].values for c, _ in st_list])
            tmu = 0.5 * (tr1 + tr2)
            teps = np.linalg.norm(tr1 - tr2, axis=1) / 2.0
            for k, (c, st) in enumerate(st_list):
                d0 = tmu[k] - tmu[0]
                dot0 = float(np.dot(tr1[k] - tr1[0], tr2[k] - tr2[0]))
                n0 = float(np.sqrt(teps[k] ** 2 + teps[0] ** 2))
                if k == 0:
                    sd_e, sn_e, s_snr, rel = 0.0, 0.0, 0.0, False
                else:
                    sd_e = float(np.linalg.norm(tmu[k] - tmu[k - 1]))
                    sn_e = float(np.sqrt(teps[k] ** 2 + teps[k - 1] ** 2))
                    s_snr = sd_e / sn_e if sn_e > 0 else 0.0
                    rel = bool(s_snr > 2.0)
                t_rows.append(
                    {
                        "arm": a_name,
                        "condition": c,
                        "stage_num": st,
                        "n_trg_pool": len(unannot_clean),
                        "n_trg_top_var": len(top200_trg),
                        "cum_disp_eucl": float(np.linalg.norm(d0)),
                        "cum_disp_unbiased_dot": float(np.sqrt(max(0.0, dot0))),
                        "t0_noise_band_exact": n0,
                        "step_dist_eucl": sd_e,
                        "step_noise_exact": sn_e,
                        "step_snr": s_snr,
                        "reliable_step": rel,
                    }
                )
        t_df = pd.DataFrame(t_rows)

        comp_rows = []
        for _, br in d_bud.iterrows():
            comp_rows.append(
                {
                    "mode": mode_name,
                    "condition": br["condition"],
                    "stage_num": int(br["stage_num"]),
                    "rep_noise_eps": float(br["rep_noise_eps"]),
                    "cum_disp_eucl": float(br["cum_disp_eucl"]),
                    "cum_disp_unbiased_dot": float(br["cum_disp_unbiased_dot"]),
                    "step_dist_eucl": float(br["step_dist_eucl"]),
                    "step_noise_exact": float(br["step_noise_exact"]),
                    "step_snr": float(br["step_snr"]),
                    "reliable_step": bool(br["reliable_step"]),
                    "lw_shrinkage": lw_sh,
                    "lw_cond": lw_cd,
                    "pooled_rms_noise_eps": p_rms,
                }
            )
        comp_df = pd.DataFrame(comp_rows)

        s6_sub = d_bud[d_bud["stage_num"] == 6]
        s7_sub = d_bud[d_bud["stage_num"] == 7]
        bud_rel_list = [
            f"{r['prev_condition'].replace('Bud_RNA_Stage','S')}->{r['condition'].replace('Bud_RNA_Stage','S')}"
            for _, r in d_bud[d_bud["reliable_step"]].iterrows()
        ]
        trg_bud = t_df[t_df["arm"] == "Bud"]
        trg_rel_list = [
            f"S{int(trg_bud.iloc[i-1]['stage_num'])}->S{int(trg_bud.iloc[i]['stage_num'])}"
            for i in range(1, len(trg_bud))
            if bool(trg_bud.iloc[i]["reliable_step"])
        ]
        summary = {
            "s6_eps": round(float(s6_sub["rep_noise_eps"].iloc[0]), 4) if len(s6_sub) else None,
            "s7_eps": round(float(s7_sub["rep_noise_eps"].iloc[0]), 4) if len(s7_sub) else None,
            "pooled_rms_noise_eps": round(p_rms, 6),
            "lw_shrinkage": round(lw_sh, 6),
            "lw_cond": round(lw_cd, 4),
            "bud_reliable_steps": bud_rel_list,
            "trg_bud_reliable_steps": trg_rel_list,
        }
        return comp_df, d_bud, c_df, t_df, summary

    swap_modes_spec = [
        ("published", None, None),
        ("swap_bio_S6r1_S7r2", {"Bud_RNA_Stage6_rep1": "Bud_RNA_Stage7_rep2", "Bud_RNA_Stage7_rep2": "Bud_RNA_Stage6_rep1"}, None),
        ("swap_qsmooth_S6r1_S7r1", {"Bud_RNA_Stage6_rep1": "Bud_RNA_Stage7_rep1", "Bud_RNA_Stage7_rep1": "Bud_RNA_Stage6_rep1"}, None),
        ("drop_S6_S7", None, {6, 7}),
    ]
    swap_comp_parts = []
    swap_summary: Dict[str, Dict] = {}
    bio_swap_outputs = None
    for m_name, l_swap, d_st in swap_modes_spec:
        comp_m, d_bud_m, c_df_m, t_df_m, sum_m = run_swap_mode(m_name, l_swap, d_st)
        swap_comp_parts.append(comp_m)
        swap_summary[m_name] = sum_m
        if m_name == "swap_bio_S6r1_S7r2":
            bio_swap_outputs = (d_bud_m, c_df_m, t_df_m)

    swap_comp_df = pd.concat(swap_comp_parts, ignore_index=True)
    swap_comp_df.to_csv(OUT_DIR / "sens_swap_bud_comparison.csv", index=False)

    bio_d_bud, bio_cross, bio_trg = bio_swap_outputs
    bio_d_bud.insert(0, "sensitivity_note", "swap_corrected_S6rep1_S7rep2")
    bio_d_bud.to_csv(OUT_DIR / "sens_swap_dynamics_bud.csv", index=False)
    bio_cross.insert(0, "sensitivity_note", "swap_corrected_S6rep1_S7rep2")
    bio_cross.to_csv(OUT_DIR / "sens_swap_cross_arm_distance.csv", index=False)
    bio_trg.insert(0, "sensitivity_note", "swap_corrected_S6rep1_S7rep2")
    bio_trg.to_csv(OUT_DIR / "sens_swap_unannot_trg_track.csv", index=False)
    print("[9b] Bud S6/S7 swap & drop sensitivity CSVs written (4 modes):")
    for m_name, sm in swap_summary.items():
        print(
            f"    {m_name:24s} S6_eps={str(sm['s6_eps']):6s} S7_eps={str(sm['s7_eps']):6s} "
            f"rms_eps={sm['pooled_rms_noise_eps']:.4f} lw={sm['lw_shrinkage']:.4f} "
            f"Bud_rel={sm['bud_reliable_steps']} TRG_rel={sm['trg_bud_reliable_steps']}"
        )

    # 9c. Leading-Edge Gene & Unnamed_TRG_PC1 Discriminator Audit
    adult_mean_mat = {
        t: xlog[[f"{t}_rep1", f"{t}_rep2"]].mean(axis=1) for t in ADULT_TISSUES
    }
    adult_mean_df = pd.DataFrame(adult_mean_mat)  # index=active genes, cols=ADULT_TISSUES

    def adult_top_info(gid: str) -> Tuple[str, float, float]:
        vals = adult_mean_df.loc[gid]
        order = np.argsort(-vals.values)
        top_t = ADULT_TISSUES[order[0]]
        top_v = float(vals.values[order[0]])
        sec_v = float(vals.values[order[1]])
        return top_t, top_v, top_v - sec_v

    def cond_mean_pair(df_mat: pd.DataFrame, gid: str, cond: str) -> float:
        return 0.5 * (float(df_mat.loc[gid, f"{cond}_rep1"]) + float(df_mat.loc[gid, f"{cond}_rep2"]))

    reg_conds_only = [c for c, _ in REG_STAGES]
    le_rows = []
    for pw in kept_pathways:
        for gid in sorted(clean_sets[pw]):
            desc = gene_desc_primary.get(gid, "UNANNOTATED")
            m_r0 = cond_mean_pair(xlog, gid, "Reg_RNA_0hr")
            m_r4 = cond_mean_pair(xlog, gid, "Reg_RNA_4hr")
            m_r6 = cond_mean_pair(xlog, gid, "Reg_RNA_6hr")
            m_r12 = cond_mean_pair(xlog, gid, "Reg_RNA_12hr")
            m_r24 = cond_mean_pair(xlog, gid, "Reg_RNA_24hr")
            m_r48 = cond_mean_pair(xlog, gid, "Reg_RNA_48hr")
            m_b1 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage1")
            m_b4 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage4")
            m_b10 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage10")

            df_r4_6 = cond_mean_pair(F_pooled_df, gid, "Reg_RNA_6hr") - cond_mean_pair(F_pooled_df, gid, "Reg_RNA_4hr")
            df_r6_12 = cond_mean_pair(F_pooled_df, gid, "Reg_RNA_12hr") - cond_mean_pair(F_pooled_df, gid, "Reg_RNA_6hr")
            df_r24_48 = cond_mean_pair(F_pooled_df, gid, "Reg_RNA_48hr") - cond_mean_pair(F_pooled_df, gid, "Reg_RNA_24hr")
            df_r6_b4 = cond_mean_pair(F_pooled_df, gid, "Reg_RNA_6hr") - cond_mean_pair(F_pooled_df, gid, "Bud_RNA_Stage4")
            df_r48_b10 = cond_mean_pair(F_pooled_df, gid, "Reg_RNA_48hr") - cond_mean_pair(F_pooled_df, gid, "Bud_RNA_Stage10")

            cons_6_12 = rep_consistent(
                float(xlog.loc[gid, "Reg_RNA_6hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_6hr_rep2"]),
                float(xlog.loc[gid, "Reg_RNA_12hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_12hr_rep2"]),
            )
            cons_24_48 = rep_consistent(
                float(xlog.loc[gid, "Reg_RNA_24hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_24hr_rep2"]),
                float(xlog.loc[gid, "Reg_RNA_48hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_48hr_rep2"]),
            )
            cons_r6_b4 = rep_consistent(
                float(xlog.loc[gid, "Bud_RNA_Stage4_rep1"]), float(xlog.loc[gid, "Bud_RNA_Stage4_rep2"]),
                float(xlog.loc[gid, "Reg_RNA_6hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_6hr_rep2"]),
            )
            reg_vec = np.array([cond_mean_pair(xlog, gid, c) for c in reg_conds_only])
            z_rho, z_p = safe_spearman(reg_vec, reg_cond_zeros)
            top_t, top_v, _ = adult_top_info(gid)

            le_rows.append(
                {
                    "pathway": pw,
                    "gene_id": gid,
                    "is_leak_flagged": bool(gid in leak_genes_set),
                    "species_os": extract_species_os(desc),
                    "description": desc,
                    "mean_log2_Reg0": m_r0,
                    "mean_log2_Reg4": m_r4,
                    "mean_log2_Reg6": m_r6,
                    "mean_log2_Reg12": m_r12,
                    "mean_log2_Reg24": m_r24,
                    "mean_log2_Reg48": m_r48,
                    "mean_log2_BudS1": m_b1,
                    "mean_log2_BudS4": m_b4,
                    "mean_log2_BudS10": m_b10,
                    "delta_log2_reg4_6": m_r6 - m_r4,
                    "delta_log2_reg6_12": m_r12 - m_r6,
                    "delta_log2_reg24_48": m_r48 - m_r24,
                    "delta_log2_reg6_vs_budS4": m_r6 - m_b4,
                    "delta_log2_reg12_vs_budS4": m_r12 - m_b4,
                    "delta_log2_reg48_vs_budS10": m_r48 - m_b10,
                    "delta_F_reg4_6": df_r4_6,
                    "delta_F_reg6_12": df_r6_12,
                    "delta_F_reg24_48": df_r24_48,
                    "delta_F_reg6_vs_budS4": df_r6_b4,
                    "delta_F_reg48_vs_budS10": df_r48_b10,
                    "consistent_reg6_12": cons_6_12,
                    "consistent_reg24_48": cons_24_48,
                    "consistent_reg6_vs_budS4": cons_r6_b4,
                    "reg_spearman_vs_exact_zeros": z_rho,
                    "reg_spearman_vs_exact_zeros_p": z_p,
                    "top_adult_tissue": top_t,
                    "top_adult_log2": top_v,
                }
            )
    le_df = pd.DataFrame(le_rows)
    le_df["abs_df_6_12"] = le_df["delta_F_reg6_12"].abs()
    le_df = le_df.sort_values(["pathway", "abs_df_6_12"], ascending=[True, False]).drop(columns=["abs_df_6_12"])
    le_df.to_csv(OUT_DIR / "leading_edge_pathways.csv", index=False)

    # TRG PC1 leading-edge genes (all 200)
    trg_pc1_load = pca_trg.components_[0]
    trg_pc2_load = pca_trg.components_[1]
    bud_s3_10_conds = [c for c, st in BUD_STAGES if st >= 3]
    reg_0_24_conds = [c for c, hr in REG_STAGES if hr <= 24]
    trg_le_rows = []
    for idx_g, gid in enumerate(top200_trg):
        m_r0 = cond_mean_pair(xlog, gid, "Reg_RNA_0hr")
        m_r6 = cond_mean_pair(xlog, gid, "Reg_RNA_6hr")
        m_r12 = cond_mean_pair(xlog, gid, "Reg_RNA_12hr")
        m_r24 = cond_mean_pair(xlog, gid, "Reg_RNA_24hr")
        m_r48 = cond_mean_pair(xlog, gid, "Reg_RNA_48hr")
        m_b1 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage1")
        m_b3 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage3")
        m_b4 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage4")
        m_b8 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage8")
        m_b10 = cond_mean_pair(xlog, gid, "Bud_RNA_Stage10")
        mean_b3_10 = float(np.mean([cond_mean_pair(xlog, gid, c) for c in bud_s3_10_conds]))
        mean_r0_24 = float(np.mean([cond_mean_pair(xlog, gid, c) for c in reg_0_24_conds]))
        cons_b1_b3 = rep_consistent(
            float(xlog.loc[gid, "Bud_RNA_Stage1_rep1"]), float(xlog.loc[gid, "Bud_RNA_Stage1_rep2"]),
            float(xlog.loc[gid, "Bud_RNA_Stage3_rep1"]), float(xlog.loc[gid, "Bud_RNA_Stage3_rep2"]),
        )
        cons_r24_48 = rep_consistent(
            float(xlog.loc[gid, "Reg_RNA_24hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_24hr_rep2"]),
            float(xlog.loc[gid, "Reg_RNA_48hr_rep1"]), float(xlog.loc[gid, "Reg_RNA_48hr_rep2"]),
        )
        reg_vec = np.array([cond_mean_pair(xlog, gid, c) for c in reg_conds_only])
        z_rho, z_p = safe_spearman(reg_vec, reg_cond_zeros)
        top_t, top_v, margin = adult_top_info(gid)
        trg_le_rows.append(
            {
                "gene_id": gid,
                "PC1_loading": float(trg_pc1_load[idx_g]),
                "PC2_loading": float(trg_pc2_load[idx_g]),
                "abs_PC1_loading": float(abs(trg_pc1_load[idx_g])),
                "mean_log2_Reg0": m_r0,
                "mean_log2_Reg6": m_r6,
                "mean_log2_Reg12": m_r12,
                "mean_log2_Reg24": m_r24,
                "mean_log2_Reg48": m_r48,
                "mean_log2_BudS1": m_b1,
                "mean_log2_BudS3": m_b3,
                "mean_log2_BudS4": m_b4,
                "mean_log2_BudS8": m_b8,
                "mean_log2_BudS10": m_b10,
                "delta_log2_budS1_to_S3": m_b3 - m_b1,
                "delta_log2_reg24_to_48": m_r48 - m_r24,
                "delta_log2_budS3_10_vs_reg0_24": mean_b3_10 - mean_r0_24,
                "consistent_budS1_to_S3": cons_b1_b3,
                "consistent_reg24_to_48": cons_r24_48,
                "reg_spearman_vs_exact_zeros": z_rho,
                "reg_spearman_vs_exact_zeros_p": z_p,
                "mean_log2_Hypostome": float(adult_mean_df.loc[gid, "Hypostome"]),
                "mean_log2_Tentacles": float(adult_mean_df.loc[gid, "Tentacles"]),
                "mean_log2_BodyColumn": float(adult_mean_df.loc[gid, "BodyColumn"]),
                "mean_log2_BuddingZone": float(adult_mean_df.loc[gid, "BuddingZone"]),
                "mean_log2_Foot": float(adult_mean_df.loc[gid, "Foot"]),
                "top_adult_tissue": top_t,
                "top_adult_log2": top_v,
                "adult_specificity_margin": margin,
            }
        )
    trg_le_df = pd.DataFrame(trg_le_rows).sort_values("abs_PC1_loading", ascending=False).reset_index(drop=True)
    trg_le_df.insert(0, "rank_abs_pc1", np.arange(1, len(trg_le_df) + 1))
    trg_le_df.to_csv(OUT_DIR / "leading_edge_trg_pc1.csv", index=False)

    # Compact curated summary table of cleanest discriminators
    disc_rows = []

    def add_pw_disc(
        phase_group: str,
        pws: List[str],
        metric_col: str,
        dlog_col: str,
        cons_col: str | None,
        n_top: int,
        ascending: bool = False,
        by_abs: bool = True,
    ) -> None:
        sub = le_df[(le_df["pathway"].isin(pws)) & (~le_df["is_leak_flagged"])].copy()
        if cons_col is not None:
            sub_cons = sub[sub[cons_col]]
            if len(sub_cons) >= 1:
                sub = sub_cons
        if by_abs:
            sub["_key"] = sub[metric_col].abs()
            sub = sub.sort_values("_key", ascending=False).head(n_top)
        else:
            sub = sub.sort_values(metric_col, ascending=ascending).head(n_top)
        for _, r in sub.iterrows():
            z_r = float(r["reg_spearman_vs_exact_zeros"])
            cons_val = bool(r[cons_col]) if cons_col is not None else True
            disc_rows.append(
                {
                    "phase_group": phase_group,
                    "source_pathway": r["pathway"],
                    "gene_id": r["gene_id"],
                    "score_metric": metric_col,
                    "score_value": float(r[metric_col]),
                    "delta_log2": float(r[dlog_col]),
                    "consistent_reps": cons_val,
                    "is_leak_flagged": bool(r["is_leak_flagged"]),
                    "reg_zero_rho": z_r,
                    "depth_flag": "DEPTH_CORR" if abs(z_r) >= 0.75 else "CLEAN",
                    "top_adult_tissue": r["top_adult_tissue"],
                    "description": r["description"],
                }
            )

    add_pw_disc(
        "Reg_4h_to_6h_dip",
        ["Wnt_canonical", "Endopeptidase_inhib", "ECM_organization", "AP_patterning", "Innate_immune"],
        "delta_F_reg4_6", "delta_log2_reg4_6", None, 10, ascending=True, by_abs=False,
    )
    add_pw_disc(
        "Reg_6h_vs_Bud_S4_split",
        ["K_ion_transport", "AP_patterning", "Wnt_canonical", "MAPK_neg_reg", "Endopeptidase_inhib"],
        "delta_F_reg6_vs_budS4", "delta_log2_reg6_vs_budS4", "consistent_reg6_vs_budS4", 10, by_abs=True,
    )
    add_pw_disc(
        "Reg_6h_to_12h_leap",
        ["Endopeptidase_inhib", "ECM_organization", "Wnt_canonical", "Innate_immune", "MAPK_neg_reg"],
        "delta_F_reg6_12", "delta_log2_reg6_12", "consistent_reg6_12", 12, by_abs=True,
    )
    add_pw_disc(
        "Reg_24h_to_48h_leap",
        ["K_ion_transport", "GPCR_signaling", "AP_patterning", "Wnt_canonical"],
        "delta_F_reg24_48", "delta_log2_reg24_48", "consistent_reg24_48", 12, by_abs=True,
    )

    for grp, asc in [("Unnamed_TRG_PC1_pos", False), ("Unnamed_TRG_PC1_neg", True)]:
        sub_t = trg_le_df.sort_values("PC1_loading", ascending=asc).head(15)
        for _, r in sub_t.iterrows():
            z_r = float(r["reg_spearman_vs_exact_zeros"])
            disc_rows.append(
                {
                    "phase_group": grp,
                    "source_pathway": "Unnamed_TRG_PC1",
                    "gene_id": r["gene_id"],
                    "score_metric": "PC1_loading",
                    "score_value": float(r["PC1_loading"]),
                    "delta_log2": float(r["delta_log2_budS3_10_vs_reg0_24"]),
                    "consistent_reps": bool(r["consistent_budS1_to_S3"]),
                    "is_leak_flagged": False,
                    "reg_zero_rho": z_r,
                    "depth_flag": "DEPTH_CORR" if abs(z_r) >= 0.75 else "CLEAN",
                    "top_adult_tissue": r["top_adult_tissue"],
                    "description": "UNANNOTATED_TRG",
                }
            )
    pd.DataFrame(disc_rows).to_csv(OUT_DIR / "top_discriminators_summary.csv", index=False)
    print(
        f"[9c] Leading-edge & TRG discriminator CSVs written: "
        f"pathways={len(le_df):,} rows, trg={len(trg_le_df)} rows, summary={len(disc_rows)} rows"
    )

    # 10. Validate zero NaNs across all CSVs & write run_metadata.json
    assert_no_nans(OUT_DIR)

    metadata = {
        "n_active_genes": int(n_active),
        "n_annotated": int(len(annotated_active)),
        "n_unannotated": int(len(unannotated_active)),
        "n_leak_flagged": int(len(leak_df)),
        "n_leak_cond_a": int(cond_a.sum()),
        "n_leak_cond_b": int(cond_b.sum()),
        "n_kept_pathways": int(len(kept_pathways)),
        "kept_pathways": kept_pathways,
        "dropped_pathways": {p: kept_status[p][1] for p in dropped_pathways},
        "wnt3_in_wnt_canonical": bool("GO:0060070" in wnt3_prop),
        "wnt3_in_wnt_signaling": bool("GO:0016055" in wnt3_prop),
        "pca_var_exp": [round(v, 4) for v in var_exp],
        "pca_method": "centered_unstandardized_GSVA_30_Bud_Reg",
        "lw_shrinkage": round(lw_shrinkage, 6),
        "lw_cond": round(lw_cond, 4),
        "pooled_rms_noise_eps": round(pooled_rms_noise, 6),
        "pooled_mean_noise_eps": round(pooled_mean_noise, 6),
        "obo_version": obo_version,
        "obo_md5": obo_md5,
        "reg_depth_zeros_rho": round(float(reg_rho), 6),
        "reg_depth_zeros_p": float(reg_p),
        "bud_depth_zeros_rho": round(float(bud_rho), 6),
        "bud_depth_zeros_p": float(bud_p),
        "qsmooth_identical_pairs": int(n_identical_sorted),
        "qsmooth_check_n_genes": int(tpm_raw.shape[0]),
        "qsmooth_cross_cond_identical_pairs": cross_cond_identical_pairs,
        "swap_sensitivity": swap_summary,
        "reg_cum_disp_vs_zeros_rho": round(float(r_cd_z), 6),
        "reg_cum_disp_vs_zeros_p": float(p_cd_z),
        "trg_pca_var_exp": [round(v, 4) for v in trg_var_exp],
        "gsva_params": {
            "kcdf": "Gaussian",
            "bandwidth": "sd(ddof=1)/4",
            "tau": 1.0,
            "mx_diff": True,
            "rank_universe": int(n_active),
        },
    }
    with open(OUT_DIR / "run_metadata.json", "w", encoding="utf-8") as f:
        json.dump(metadata, f, indent=2)
    print(f"[OK] Saved run_metadata.json -> {OUT_DIR / 'run_metadata.json'}")
    print("=" * 72)


if __name__ == "__main__":
    main()
