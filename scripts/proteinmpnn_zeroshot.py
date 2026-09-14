#!/usr/bin/env python
"""ProteinMPNN zero-shot structural log-likelihood-ratio (LLR) for a set of point
substitutions on a folded WT scaffold. This is the second, independent predictor in
the lead-enzyme ddG battery — structure-conditioned and NOT trained on any stability
data (ProteinMPNN was trained for sequence recovery), so it carries no stability-
dataset leakage, complementing the stability-supervised ThermoMPNN.

Score per mutation: LLR = log P(mut | structure, context) - log P(wt | ...), from the
vanilla ProteinMPNN (v_48_020) log-probs at the mutated position. We report
pmpnn_destab = -LLR so that, as everywhere in this battery, a POSITIVE value means the
substitution is disfavoured / destabilising (mutant less probable than WT given the
fold).

Reuses the ProteinMPNN implementation + vanilla weights bundled in the ThermoMPNN
repo, so no extra install beyond torch. Runs on CPU.
"""
from __future__ import annotations
import argparse
import os
import re
import sys
from pathlib import Path

import torch

MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")
ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"


def load_vanilla_mpnn(repo: Path, version="v_48_020.pt"):
    from protein_mpnn_utils import ProteinMPNN
    ckpt = torch.load(repo / "vanilla_model_weights" / version, map_location="cpu")
    model = ProteinMPNN(
        ca_only=False, num_letters=21, node_features=128, edge_features=128,
        hidden_dim=128, num_encoder_layers=3, num_decoder_layers=3,
        k_neighbors=ckpt["num_edges"], augment_eps=0.0,
    )
    model.load_state_dict(ckpt["model_state_dict"])
    model.eval()
    return model


def read_mutations(path: Path):
    out = []
    for ln in path.read_text().splitlines():
        m = MUT_RE.match(ln.strip())
        if m:
            out.append((m.group(1), int(m.group(2)), m.group(3), ln.strip()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, type=Path, help="ThermoMPNN repo dir")
    ap.add_argument("--pdb", required=True, type=Path)
    ap.add_argument("--chain", default="A")
    ap.add_argument("--mutations", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    sys.path.insert(0, str(a.repo))
    from protein_mpnn_utils import tied_featurize, alt_parse_PDB

    device = torch.device("cpu")
    model = load_vanilla_mpnn(a.repo).to(device)

    pdb = alt_parse_PDB(str(a.pdb), a.chain)
    feats = tied_featurize([pdb[0]], device, None, None, None, None, None, None,
                           ca_only=False)
    X, S, mask, lengths, chain_M, chain_encoding_all = feats[0], feats[1], feats[2], feats[3], feats[4], feats[5]
    residue_idx = feats[12]

    with torch.no_grad():
        _, _, log_probs = model(X, S, mask, chain_M, residue_idx, chain_encoding_all, None)
    lp = log_probs[0]                        # [L, 21]
    seq = "".join(ALPHABET[i] for i in S[0].tolist())   # structure's WT sequence
    L = lp.shape[0]

    muts = read_mutations(a.mutations)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w") as o:
        o.write("mutation\tllr\tpmpnn_destab\twt_match\n")
        for wt, pos, mut, raw in muts:
            i = pos - 1                      # 1-based WT residue -> 0-based tensor index
            if i < 0 or i >= L:
                o.write(f"{raw}\tNA\tNA\t0\n"); continue
            wt_match = int(i < len(seq) and seq[i] == wt)
            llr = (lp[i, ALPHABET.index(mut)] - lp[i, ALPHABET.index(wt)]).item()
            o.write(f"{raw}\t{llr:.3f}\t{-llr:.3f}\t{wt_match}\n")
    nmis = sum(1 for wt, pos, mut, _ in muts
               if not (0 <= pos - 1 < len(seq) and seq[pos - 1] == wt))
    print(f"[{a.pdb.stem}] {len(muts)} mutations scored -> {a.out} "
          f"(WT-mismatch {nmis}; L={L})")


if __name__ == "__main__":
    main()
