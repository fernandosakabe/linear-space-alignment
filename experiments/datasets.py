"""Read the original structural benchmark files without executing bundled scripts."""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile
from Bio.Data.PDBData import protein_letters_3to1_extended

ROOT = Path(__file__).resolve().parents[1]

@dataclass
class Structure:
    name: str
    sequence: str
    index: dict
    chains: set
    scop: str | None

@dataclass
class ReferencePair:
    dataset: str
    name: str
    a: Structure
    b: Structure
    references: list[set]


def read_structure(archive, path):
    text = archive.read(path).decode()
    residues = {}
    for line in text.splitlines():
        if line.startswith('ENDMDL'):
            break
        if line[:6].strip() not in ('ATOM','HETATM') or line[12:16].strip() != 'CA':
            continue
        residue = line[17:20].strip()
        if residue not in protein_letters_3to1_extended:
            continue
        key = (line[21].strip(), line[22:27].strip())
        residues.setdefault(key, protein_letters_3to1_extended[residue])
    match = re.search(r'ASTRAL SCOP-sccs:\s*(\S+)', text)
    sequence = ''.join(residues.values())
    return Structure(Path(path).stem, sequence, {key:i for i,key in enumerate(residues)}, {key[0] for key in residues}, match.group(1) if match else None)


def load_structural():
    pairs, exclusions, structures = [], [], {}
    archive_path = ROOT / 'data/raw/stra_eval.zip'
    if not archive_path.exists():
        raise FileNotFoundError('Run python experiments/fetch_data.py first')
    with zipfile.ZipFile(archive_path) as archive:
        for dataset in ('RIPC','SISY-pairwise'):
            names = sorted(n for n in archive.namelist() if n.startswith(f'STRA_EVAL/{dataset}/REFAL/') and n.endswith('.xml'))
            for name in names:
                xml = ET.fromstring(archive.read(name))
                members = [m.text.strip() for m in xml.findall('members/member')]
                if len(members) != 2:
                    raise ValueError(f'Expected two members in {name}')
                loaded = []
                for member in members:
                    key = (dataset,member)
                    if key not in structures:
                        structures[key] = read_structure(archive,f'STRA_EVAL/{dataset}/PDB/{member}.pdb')
                    loaded.append(structures[key])
                a,b = loaded
                if len(a.chains) != 1 or len(b.chains) != 1:
                    exclusions.append({'dataset':dataset,'pair':Path(name).stem,'reason':'multiple peptide chains; a single sequence would create artificial adjacency'})
                    continue
                references = []
                missing = 0
                mismatches = 0
                for alternative in xml.findall('alternative'):
                    ref = set()
                    for row in alternative.findall('mequivalences/row'):
                        entries = [cell.text.split(':') for cell in row.findall('meq')]
                        if len(entries) != 2 or any(len(e)!=3 for e in entries):
                            continue
                        indices = []
                        for structure,entry in zip((a,b),entries):
                            key = (entry[2].strip(),entry[0].strip())
                            if key not in structure.index:
                                missing += 1
                                break
                            index = structure.index[key]
                            if structure.sequence[index] != entry[1].strip():
                                mismatches += 1
                            indices.append(index)
                        if len(indices)==2:
                            ref.add(tuple(indices))
                    if ref:
                        references.append(ref)
                if missing or mismatches or not references:
                    exclusions.append({'dataset':dataset,'pair':Path(name).stem,'reason':f'reference mapping issue: missing={missing}, residue_mismatches={mismatches}, nonempty_alternatives={len(references)}'})
                    continue
                pairs.append(ReferencePair(dataset,Path(name).stem,a,b,references))
        # Include all supplied RIPC domains for the SCOP sanity check, including
        # domains that do not have an associated reference residue alignment.
        domains = []
        for path in sorted(n for n in archive.namelist() if n.startswith('STRA_EVAL/RIPC/PDB/') and n.endswith('.pdb')):
            structure = read_structure(archive,path)
            if structure.scop and len(structure.chains)==1 and structure.sequence:
                domains.append(structure)
    return pairs,exclusions,domains


def fasta_sequence(name):
    lines = (ROOT / 'data/raw' / name).read_text().splitlines()
    if not lines or not lines[0].startswith('>'):
        raise ValueError(f'Not a FASTA response: {name}')
    return ''.join(line.strip() for line in lines if not line.startswith('>')).upper()


def aligned_pairs(result):
    i,j = result.start_a,result.start_b
    pairs = set()
    for a,b in zip(result.aligned_a,result.aligned_b):
        if a!='-' and b!='-':
            pairs.add((i,j))
        i += a!='-'
        j += b!='-'
    assert (i,j)==(result.end_a,result.end_b)
    return pairs
