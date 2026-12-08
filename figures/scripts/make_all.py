"""Regenerate every figure and re-insert them into the chapters.

    cd figures/scripts
    python make_all.py

Requires numpy, scipy and matplotlib.
"""
import os
import runpy

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
reg = os.path.join(HERE, "..", "figures.json")
if os.path.exists(reg):
    os.remove(reg)
for script in ["figs_part1_2.py", "figs_part3_4.py", "figs_part5_6.py", "figs_new_topics.py", "figs_second_pass.py", "figs_revision2.py", "insert_figures.py"]:
    print(f"--- {script}")
    runpy.run_path(script, run_name="__main__")
