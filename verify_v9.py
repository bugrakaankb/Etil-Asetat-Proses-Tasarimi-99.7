"""V9 kaynak paketini ve kayitli kutle denkliklerini Python 3 ile denetler."""
from pathlib import Path
import csv, io, math, zipfile
from xml.etree import ElementTree as ET

def check():
    base = Path(__file__).resolve().parent
    with zipfile.ZipFile(base / "Etil_V9_Kod.zip") as archive:
        assert archive.testzip() is None
        assert sum(n.endswith(".m") for n in archive.namelist()) == 49
        def read(name):
            return archive.read("Etil_V9/" + name)
        def rows(name):
            return list(csv.DictReader(io.StringIO(read(name).decode("utf-8-sig"))))
        network = rows("CHEMCAD/V9.csv")
        streams = rows("Sonuclar/Akimlar_MATLAB.csv")
        saved = {r["Birim"]: float(r["Fark_kg_h"]) for r in rows("Sonuclar/Denge.csv")}
        for table in (network, streams):
            assert [int(r["S"]) for r in table] == list(range(1,46))
        mass = {int(r["S"]):float(r["kg_h"]) for r in streams}
        assert all(math.isfinite(m) and m >= 0 for m in mass.values())
        assert network[42]["Hedef"] == network[29]["Kaynak"] == "FV_103"
        assert mass[43] == mass[30]
        devices = {r[k] for r in network for k in ("Kaynak","Hedef")} - {"Sinir"}
        assert len(devices) == 27
        for name in devices | {"Genel"}:
            group = devices if name == "Genel" else {name}
            delta = math.fsum(mass[int(r["S"])] * ((r["Hedef"] in group) -
                    (r["Kaynak"] in group)) for r in network)
            assert abs(delta - saved[name]) < 1e-6 and abs(delta) < 0.01, name
        assert abs(saved["Kisim_1"]+saved["Kisim_2"]-saved["Genel"]) < 1e-6
        with zipfile.ZipFile(io.BytesIO(read("Simulink/EA_V9_Kutle.slx"))) as slx:
            assert slx.testzip() is None
            root = ET.fromstring(slx.read("simulink/systems/system_root.xml"))
        blocks = {b.get("SID"): b for b in root.findall("Block")}
        assert len(blocks) == len(root.findall("Block"))
        def prop(obj, key):
            return obj.find("P[@Name='%s']" % key).text
        ports = {}
        ids = set()
        for link in root.findall("Line"):
            src = blocks[prop(link,"Src").split("#")[0]]
            dst, port = prop(link,"Dst").split("#in:")
            target = blocks[dst]
            assert (dst,port) not in ports
            ports[dst,port] = src
            if src.get("BlockType") == "Constant":
                i = int(src.get("Name").split("_")[0][1:])
                ids.add(i)
                assert abs(float(prop(src,"Value")) - mass[i]) < 1e-7
                assert target.get("BlockType") == "Sum"
            else:
                assert target.get("BlockType") == "ToWorkspace"
                assert prop(target,"VariableName") == src.get("Name")
        assert ids == set(mass)
        for sid, block in blocks.items():
            if block.get("BlockType") != "Sum":
                continue
            total = math.fsum(float(prop(ports[sid,str(j)],"Value")) *
                (1 if op == "+" else -1) for j,op in enumerate(prop(block,"Inputs"),1))
            assert abs(total - saved[block.get("Name")]) < 1e-6
        print("OK: 49 MATLAB files, 45 streams, 27 units, %d blocks, %d lines, %.9f kg/h"
              % (len(blocks), len(ports), saved["Genel"]))
if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    check()
