# -*- mode: python ; coding: utf-8 -*-
# PyInstaller build of the command line tool that the GUI (gui.json) runs:
#   pip install --no-deps . && pyinstaller --noconfirm gui/simsi_transfer.spec
# writes dist/simsi_transfer/ with the simsi_transfer executable.
import os

from PyInstaller.utils.hooks import collect_data_files, copy_metadata

root = os.path.dirname(SPECPATH)

a = Analysis(
    [os.path.join(SPECPATH, "cli.py")],
    datas=[(os.path.join(root, "simsi_transfer", "utils", "ThermoRawFileParser"), "simsi_transfer/utils/ThermoRawFileParser")]
    + collect_data_files("maracluster_launcher")  # the maracluster binary
    + copy_metadata("simsi_transfer"),  # for the version in the log
    hiddenimports=["lxml._elementpath"],
)
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="simsi_transfer", console=True)
coll = COLLECT(exe, a.binaries, a.datas, name="simsi_transfer")
