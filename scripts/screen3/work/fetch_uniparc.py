#!/usr/bin/env python3
"""Fetch UniParc sequences (FASTA) for the 509 gamma UniParc-only UniRef50 members."""
import json, time, urllib.request, urllib.error, os

members = json.load(open("uniparc_gamma_members.json"))
out_path = "uniparc_gamma.faa"
done = set()
if os.path.exists(out_path):
    for line in open(out_path):
        if line.startswith(">"):
            done.add(line[1:].split()[0])
print("already fetched:", len(done), flush=True)

fail = []
with open(out_path, "a") as out:
    for i, m in enumerate(members):
        upi = m["memberId"]
        if upi in done:
            continue
        url = f"https://rest.uniprot.org/uniparc/{upi}?format=fasta"
        for attempt in range(3):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "crtx-screen3/1.0"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    txt = r.read().decode()
                break
            except Exception as e:
                txt = None
                time.sleep(2 * (attempt + 1))
        if not txt or not txt.startswith(">"):
            fail.append(upi)
            continue
        lines = txt.strip().split("\n")
        header = f">{upi} {m.get('organismName','')} taxid={m.get('organismTaxId')}"
        seq = "".join(lines[1:])
        out.write(header + "\n")
        for j in range(0, len(seq), 60):
            out.write(seq[j:j+60] + "\n")
        if (i + 1) % 100 == 0:
            print(f"{i+1}/{len(members)}", flush=True)
        time.sleep(0.15)

print("failures:", fail)
json.dump(fail, open("uniparc_fetch_failures.json", "w"))
