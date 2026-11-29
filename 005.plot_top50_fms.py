#!/usr/bin/env python3
from pathlib import Path
import csv
import hashlib
import math
import re
import statistics

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
SUMMARY_DIR = ROOT / 'analysis'
SUMMARY_DIR.mkdir(exist_ok=True)
N_TOP = 50  # Overridden from 000.config.sh, read without executing shell code.

config = (ROOT / '000.config.sh').read_text()
match = re.search(r'^N_TOP="?(\d+)"?\s*$', config, re.MULTILINE)
if not match:
    raise RuntimeError('N_TOP must be a literal integer in 000.config.sh')
N_TOP = int(match.group(1))
if N_TOP < 1:
    raise RuntimeError('N_TOP must be positive')

score_keys = ('Descriptor_Score', 'Grid_Score', 'Pharmacophore_Score')

def read_mol2(path):
    items = []
    meta = {}
    expect_name = False
    with path.open() as fh:
        for line in fh:
            match = re.match(r'^\s*#{3,}\s*([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(\S+)', line)
            if match:
                meta[match.group(1)] = match.group(2)
            if line.strip() == '@<TRIPOS>MOLECULE':
                expect_name = True
                continue
            if expect_name:
                expect_name = False
                missing = [k for k in score_keys if k not in meta]
                if missing:
                    raise ValueError(f'{path.name}: molecule {len(items)+1}: missing {missing}')
                scores = {k: float(meta[k]) for k in score_keys}
                if not all(math.isfinite(x) for x in scores.values()):
                    raise ValueError(f'{path.name}: nonfinite scores')
                if not math.isclose(scores['Descriptor_Score'],
                                    scores['Grid_Score'] + scores['Pharmacophore_Score'],
                                    abs_tol=0.05, rel_tol=0):
                    raise ValueError(f'{path.name}: descriptor != grid + FMS for molecule {len(items)+1}')
                items.append({'name': line.strip(), 'index': len(items)+1, **scores})
                meta = {}
    return items

selected = {}
manifest = []
for method, prefix in [('DRef', 'DRef_ON'), ('WRef', 'WRef_OFF')]:
    path = ROOT / method / 'zzz.scripts' / 'results' / f'Rescored_{prefix}_ranked.mol2'
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f'Missing ranked Descriptor Grid+FMS MOL2: {path}')
    molecules = read_mol2(path)
    if len(molecules) < N_TOP:
        raise ValueError(f'{method}: {len(molecules)} scored molecules; need {N_TOP}')
    selected[method] = sorted(molecules, key=lambda x: (x['Descriptor_Score'], x['index']))[:N_TOP]
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest.append(f'{sha}  {path.relative_to(ROOT)}')
    print(f'{method}: {len(molecules)} scored molecules; selected {N_TOP} by Descriptor Score')

with (SUMMARY_DIR / 'Top50_FMS_Scores.csv').open('w', newline='') as fh:
    writer = csv.writer(fh)
    writer.writerow(['Method', 'Rank_by_Descriptor', 'Molecule_Index', 'Molecule_Name',
                     'Descriptor_Score', 'Grid_Score', 'FMS_Score'])
    for method in ('DRef', 'WRef'):
        for rank, mol in enumerate(selected[method], 1):
            writer.writerow([method, rank, mol['index'], mol['name'],
                             mol['Descriptor_Score'], mol['Grid_Score'], mol['Pharmacophore_Score']])

values = [[mol['Pharmacophore_Score'] for mol in selected[m]] for m in ('DRef', 'WRef')]
fig, ax = plt.subplots(figsize=(7.2, 5.2))
ax.boxplot(values, labels=['DRef', 'WRef'], showmeans=True, widths=0.45)
for i, arr in enumerate(values, 1):
    # Deterministic, evenly spaced offsets show individual molecules without randomness.
    offsets = [((j % 9) - 4) * 0.022 for j in range(len(arr))]
    ax.scatter([i + offset for offset in offsets], arr, s=15, alpha=0.65, zorder=3)
ax.set_ylabel('Full-reference FMS Score (lower is better)')
ax.set_title(f'Top {N_TOP} by Descriptor Score: DRef vs WRef (2GQG)')
ax.grid(axis='y', alpha=0.25)
fig.tight_layout()
fig.savefig(SUMMARY_DIR / 'Top50_FMS_Distribution.png', dpi=300)
fig.savefig(SUMMARY_DIR / 'Top50_FMS_Distribution.pdf')
plt.close(fig)

with (SUMMARY_DIR / 'Top50_FMS_Summary.txt').open('w') as fh:
    for method, arr in zip(('DRef', 'WRef'), values):
        line = (f'{method}: n={len(arr)}, mean={statistics.mean(arr):.6f}, '
                f'median={statistics.median(arr):.6f}, '
                f'min={min(arr):.6f}, max={max(arr):.6f}\n')
        print(line, end='')
        fh.write(line)
(SUMMARY_DIR / 'input_checksums.sha256').write_text('\n'.join(manifest) + '\n')
print(f'Figures and data: {SUMMARY_DIR}')
