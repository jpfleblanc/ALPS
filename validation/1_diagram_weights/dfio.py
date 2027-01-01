# SPDX-License-Identifier: MIT
"""Shared helpers: opendf-layout HDF5 files and running both programs.

Programs are taken from the environment so that no local path is recorded:
  ORIGINAL_BIN  directory with hub_df_* and generate_atomic of CQMP/opendf df9499e
  ALPS_BIN    directory with opendf and opendf_atomic of ALPS
"""
import os
import subprocess

import h5py
import numpy as np


def fgrid(beta, nf):
    return 1j * np.pi / beta * (2 * np.arange(-nf, nf) + 1)


def bgrid(beta, nb):
    return 2j * np.pi / beta * np.arange(-nb + 1, nb)


def _write(group, name, data, grids):
    def cplx(parent, key, x):
        x = np.asarray(x, dtype=complex)
        d = parent.create_dataset(key, data=np.stack([x.real, x.imag], axis=-1))
        d.attrs["__complex__"] = 1

    g = group.create_group(name)
    cplx(g, "data", data)
    for i, grid in enumerate(grids):
        cplx(g.create_group(f"grids/{i}"), "values", grid)


def write_input(path, beta, gw, delta, f_uu, f_ud):
    """gw, delta: (2 nf); f_uu, f_ud: (2 nb - 1, 2 nf, 2 nf)."""
    w, W = fgrid(beta, len(gw) // 2), bgrid(beta, (len(f_uu) + 1) // 2)
    with h5py.File(path, "w") as f:
        top = f.create_group("dmft")
        for s in "01":
            _write(top, "gw" + s, gw, [w])
            _write(top, "delta" + s, delta, [w])
        _write(top, "F00", f_uu, [W, w, w])
        _write(top, "F01", f_ud, [W, w, w])


def read(path, name):
    with h5py.File(path, "r") as f:
        d = f[name + "/data"][()]
    return d[..., 0] + 1j * d[..., 1]


def run(which, lattice, inp, out, env=os.environ, **kw):
    """Run 'original' or 'ALPS'; returns the CompletedProcess. The original binary names are per lattice."""
    if which == "original":
        name = {"square": "cubic2d"}.get(lattice, lattice)
        cmd = [os.path.join(env["ORIGINAL_BIN"], "hub_df_" + name)]
    else:
        cmd = [os.path.join(env["ALPS_BIN"], "opendf"), "--lattice=" + lattice]
    kw = {"input": os.path.abspath(inp), "output": os.path.abspath(out), **kw}
    cmd += [f"--{k}={v}" for k, v in kw.items()]
    if os.path.exists(out):
        os.remove(out)
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                       cwd=os.path.dirname(os.path.abspath(out)))
    if r.returncode:
        raise RuntimeError(f"{which} exited with {r.returncode}: {r.stderr[-800:]}")
    return r
