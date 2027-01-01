#!/bin/bash
# What the programs report for a divergent ladder and for iterations that did not converge.
# usage: divergence.sh     ($ALPS_BIN, and $ORIGINAL_BIN to run the original program as well)
A=${ALPS_BIN:?}; D=$(mktemp -d); trap 'rm -rf $D' EXIT; cd $D
show() { python3 - "$1" <<'P'
import h5py, sys
with h5py.File(sys.argv[1]) as f:
    st = {k: float(v[()]) for k, v in f["df/status"].items() if k in ("converged", "ladder_valid", "max_eigenvalue")} if "df/status" in f else "none"
    x = f["df/spin_susc_W0.000000_k/data"][()][..., 0] if "df/spin_susc_W0.000000_k" in f else None
    print("   saved: spin_susc", "none" if x is None else f"from {x.min():.3f} to {x.max():.3f}", "  status:", st)
P
}
run() { echo "--- Hubbard atom as impurity, square lattice 8x8: U=$1 beta=$2 nbosonic=$3, at most $4 iterations to 1e-8"
  $A/opendf_atomic --U=$1 --beta=$2 --nfermionic=10 --nbosonic=$3 --output=in.h5 > /dev/null; o="--input=in.h5 --inp_section=atomic --kpts=8 --nbosonic=$3 --df_sc_cutoff=1e-8 --df_sc_iter=$4"
  $A/opendf --lattice=square $o --output=a.h5 > a.log 2> a.err; echo "ALPS: exit code $?"; grep -E "^(Error|Warning: the dual)" a.log a.err | cut -d: -f2- | cut -c1-230; show a.h5
  if [ -n "$ORIGINAL_BIN" ]; then $ORIGINAL_BIN/hub_df_cubic2d $o --output=o.h5 > o.log 2>&1; echo "original: exit code $?; $(grep -c 'Determinant : (-' o.log) times a negative determinant in the log"; show o.h5; fi; rm -f *.h5; }
run 8 4 1 60
run 2 2 2 60
