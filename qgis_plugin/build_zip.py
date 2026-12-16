"""Build cuthi_interpolation.zip for "Install from ZIP" or plugins.qgis.org.

Copies the shared fast_cuthi.py into the plugin folder first, so the plugin
always ships the same code as fast_cuthi/fast_cuthi.py, and adds the LICENSE.

Run from anywhere: python build_zip.py
"""
import os
import shutil
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
PLUGIN = "cuthi_interpolation"
SOURCE = os.path.join(HERE, "..", "fast_cuthi", "fast_cuthi.py")
LICENSE = os.path.join(HERE, "..", "LICENSE")


def main():
    shutil.copyfile(SOURCE, os.path.join(HERE, PLUGIN, "fast_cuthi.py"))
    target = os.path.join(HERE, PLUGIN + ".zip")
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as zf:
        for root, dirs, files in os.walk(os.path.join(HERE, PLUGIN)):
            dirs[:] = [d for d in dirs if d != "__pycache__"]
            for name in sorted(files):
                if name.endswith((".pyc", ".zip")):
                    continue
                path = os.path.join(root, name)
                zf.write(path, os.path.relpath(path, HERE))
        zf.write(LICENSE, PLUGIN + "/LICENSE")
    print("Wrote", target)


if __name__ == "__main__":
    main()
