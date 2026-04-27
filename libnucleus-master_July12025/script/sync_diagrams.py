#!/usr/bin/env python3

def sync_file(fin, fout):
    with open(fin, encoding='utf-8') as f:
        content = f.read()
    with open(fout, 'w', encoding='utf-8') as f:
        content = content.replace("mbpt.hpp", "gmbpt.hpp")
        content = content.replace("MBPT", "GMBPT")
        content = content.replace("double r", "z64 r")
        content = content.replace("double b", "z64 b")
        content = content.replace("const double v", "const z64 v")
        content = content.replace("const double t", "const z64 t")
        content = content.replace("const double de", "const z64 de")
        f.write(content)


files = {
    "./src/libnucleus/mbpt_diag_1bp.cpp": "./src/libgamow/gmbpt_diag_1bp.cpp",
    "./src/libnucleus/mbpt_diag_1bh.cpp": "./src/libgamow/gmbpt_diag_1bh.cpp",
    "./src/libnucleus/mbpt_diag_2bpp.cpp": "./src/libgamow/gmbpt_diag_2bpp.cpp",
    "./src/libnucleus/mbpt_diag_2bhp.cpp": "./src/libgamow/gmbpt_diag_2bhp.cpp",
    "./src/libnucleus/mbpt_diag_2bhh.cpp": "./src/libgamow/gmbpt_diag_2bhh.cpp",
    "./src/libnucleus/mbpt_ef_op.cpp": "./src/libgamow/gmbpt_ef_op.cpp",
}

for fin, fout in files.items():
    sync_file(fin, fout)
