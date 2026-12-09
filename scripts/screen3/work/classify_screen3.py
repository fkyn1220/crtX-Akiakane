#!/usr/bin/env python3
"""screen3 classification: apply screen1's classify() rules verbatim to new candidates
from UniParc evaluation + proteome HMM hits evaluation, dedup to species level,
and separate (a) species new to the screen1 list, (b) corroborating hits for listed species.
Inputs (in work dir):
  uniparc_eval.json       (from evaluate.py on uniparc_gamma.faa) + uniparc_gamma_members.json
  proteome_hits_eval.json (from evaluate.py on proteome_hits.faa; accession key = PROT|GENOME)
  tree_clade.json         {accession_key: true/false} membership in validated clade (optional)
Output: screen3_classified.json
"""
import json, os, re, sys

WORK = os.path.dirname(os.path.abspath(__file__))
S1 = "/home/hatch/workspace/crtx-bacteria/screen1/work"

VALIDATED = {"BBA66854.1", "Q01330.1", "P21686", "L0BH17"}

def classify(acc, bits, idmax, length, nmotif, in_clade):
    """Verbatim logic of screen1 classify.py (reasons shortened)."""
    full = 380 <= length <= 480
    if acc in VALIDATED:
        return "確実"
    if not full:
        if bits is not None and bits >= 150:
            return "要検討"
        return "偽陽性の疑い"
    if bits is not None and bits < 150:
        return "偽陽性の疑い"
    if bits is None:
        return "要検討"
    if bits >= 500 and idmax >= 42 and in_clade is not False:
        return "確実"
    if bits >= 500 and idmax >= 42 and in_clade is False:
        return "候補"
    if bits >= 300 and idmax >= 30:
        return "候補"
    return "要検討"

def species_key(org):
    """Normalize an organism name to a species-level key, mirroring screen1 conventions.
    Returns (key, level): level is 'species' for binomial / Candidatus / 'Genus sp. STRAIN'
    units, 'genus-only' for bare-genus or 'unclassified Genus' labels (not list-appendable)."""
    if not org:
        return None, "genus-only"
    name = org.strip()
    name = re.sub(r"\s*\(.*\)\s*$", "", name)
    toks = name.split()
    if not toks:
        return None, "genus-only"
    if toks[0].lower() == "unclassified" and len(toks) >= 2:
        return " ".join(toks[:2]), "genus-only"
    if toks[0].lower() == "candidatus" and len(toks) >= 3:
        return " ".join(toks[:3]), "species"
    if len(toks) >= 2 and toks[1] == "sp.":
        return name, "species"  # unnamed strain: whole label is the unit (screen1 convention)
    if len(toks) >= 2 and toks[1] not in ("sp.",):
        return " ".join(toks[:2]), "species"
    return name, "genus-only"

# existing species
existing = {}
for o in json.load(open(f"{S1}/classified_reps.json")):
    existing[species_key(o["species"])[0]] = o

clade = {}
if os.path.exists(os.path.join(WORK, "tree_clade.json")):
    clade = json.load(open(os.path.join(WORK, "tree_clade.json")))

candidates = []  # unified records

# --- UniParc ---
members = {m["memberId"]: m for m in json.load(open(os.path.join(WORK, "uniparc_gamma_members.json")))}
tax = json.load(open(f"{S1}/uniref50_taxonomy.json"))
for e in json.load(open(os.path.join(WORK, "uniparc_eval.json"))):
    m = members.get(e["accession"], {})
    org = m.get("organismName", "")
    lin = tax.get(str(m.get("organismTaxId")), {}).get("lineage", [])
    ranks = {r[0]: r[1] for r in lin}
    candidates.append({
        "source": "UniParc(UniRef50)",
        "accession": e["accession"],
        "organism": org,
        "species": species_key(org)[0], "unit_level": species_key(org)[1],
        "order": ranks.get("order"), "family": ranks.get("family"), "genus": ranks.get("genus"),
        "length": e["length"], "hmm_bits": e["hmm_bits"], "hmm_evalue": e["hmm_evalue"],
        "id_aki": e["id_aki"], "ev_aki": e["ev_aki"], "id_pan": e["id_pan"],
        "motifs": e["motifs"], "seq": e["seq"], "genome": None,
    })

# --- Proteome hits ---
if os.path.exists(os.path.join(WORK, "proteome_hits_eval.json")):
    ginfo = {g["accession"]: g for g in json.load(open(os.path.join(WORK, "reference_genomes_full.json")))}
    for e in json.load(open(os.path.join(WORK, "proteome_hits_eval.json"))):
        prot, genome = e["accession"].split("|")
        g = ginfo.get(genome, {})
        org = g.get("organism_name", "")
        candidates.append({
            "source": "proteome-HMM",
            "accession": prot,
            "organion": org,
            "organism": org,
            "species": species_key(org)[0], "unit_level": species_key(org)[1],
            "order": None, "family": None, "genus": (org.split() or [None])[0],
            "length": e["length"], "hmm_bits": e["hmm_bits"], "hmm_evalue": e["hmm_evalue"],
            "id_aki": e["id_aki"], "ev_aki": e["ev_aki"], "id_pan": e["id_pan"],
            "motifs": e["motifs"], "seq": e["seq"], "genome": genome,
        })

for c in candidates:
    idmax = max(c["id_aki"] or 0, c["id_pan"] or 0)
    c["idmax"] = idmax
    key = c["accession"] + ("|" + c["genome"] if c["genome"] else "")
    c["in_clade"] = clade.get(key, clade.get(c["accession"]))
    c["verdict"] = classify(c["accession"], c["hmm_bits"], idmax, c["length"], c["motifs"], c["in_clade"])

# species-level dedup: keep best (verdict rank, then hmm_bits) per species
rank = {"確実": 0, "候補": 1, "要検討": 2, "偽陽性の疑い": 3}
byspecies = {}
for c in candidates:
    sp = c["species"]
    if sp is None or c.get("unit_level") == "genus-only":
        continue
    cur = byspecies.get(sp)
    if cur is None or (rank[c["verdict"]], -(c["hmm_bits"] or 0)) < (rank[cur["verdict"]], -(cur["hmm_bits"] or 0)):
        byspecies[sp] = c

new_species, corroborating = [], []
for sp, c in sorted(byspecies.items()):
    if sp in existing:
        corroborating.append({"species": sp, "screen1_verdict": existing[sp]["verdict"],
                              "screen3_verdict": c["verdict"], "accession": c["accession"],
                              "source": c["source"], "hmm_bits": c["hmm_bits"]})
    else:
        new_species.append(c)

json.dump({"new_species": new_species, "corroborating": corroborating,
           "n_candidates_total": len(candidates)},
          open(os.path.join(WORK, "screen3_classified.json"), "w"), ensure_ascii=False, indent=1)
from collections import Counter
print("candidates total:", len(candidates))
print("species-level distinct:", len(byspecies))
print("NEW species:", len(new_species), Counter(c["verdict"] for c in new_species))
print("corroborating (already listed):", len(corroborating))
