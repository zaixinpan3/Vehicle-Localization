"""Download the seven public LOCSP releases and verify their Dataverse hashes."""
import argparse
from hashlib import md5
import json
from pathlib import Path
from shutil import copyfileobj
from urllib.request import urlopen

API = "https://entrepot.recherche.data.gouv.fr/api"
DOI = "doi:10.57745/YCXRWF"
FILES = {631305: "CR1.zip", 631294: "CR2.zip", 631295: "CR3.zip", 631304: "CR4.zip",
         631302: "CR5.zip", 631301: "CR6.zip", 631303: "CR7.zip",
         631308: "Readme.md", 631613: "tf_static_locsp.json"}


def verify(path, digest, size):
    if not path.is_file() or path.stat().st_size != size:
        return False
    value = md5()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 << 20), b""):
            value.update(block)
    return value.hexdigest() == digest


def download(folder):
    folder.mkdir(parents=True, exist_ok=True)
    with urlopen(f"{API}/datasets/:persistentId/?persistentId={DOI}", timeout=120) as response:
        records = json.load(response)["data"]["latestVersion"]["files"]
    files = {r["dataFile"]["id"]: r["dataFile"] for r in records}
    for identifier, name in FILES.items():
        record, dest = files[identifier], folder/name
        if not verify(dest, record["md5"], record["filesize"]):
            part = dest.with_name(dest.name+".part")
            with urlopen(f"{API}/access/datafile/{identifier}", timeout=120) as src, part.open("wb") as out:
                copyfileobj(src, out, 4 << 20)
            if not verify(part, record["md5"], record["filesize"]):
                raise ValueError(f"Dataverse checksum mismatch for {name}")
            part.replace(dest)
        print(name, record["md5"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    download(parser.parse_args().folder)
