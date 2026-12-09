"""Recover the FITS cutouts and the MAST star catalogue for the recorded run."""
import gzip
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from urllib.parse import urlencode
from urllib.request import urlopen

from orbit import HERE

def fetch(url):
    with urlopen(url, timeout=40) as response:
        data=response.read()
    return gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data

def get_frame(row):
    path=HERE/"fits"/f"{row['id']}.fits"
    data=path.read_bytes() if path.exists() else fetch(row["url"])
    if not data.startswith(b"SIMPLE  ="):
        raise ValueError(f"Invalid FITS payload for {row['id']}")
    expected=by_id.get(row["id"])
    if expected and sha256(data).hexdigest()!=expected:
        print(f"Archive bytes differ from the recorded hash for {row['id']}.")
    path.write_bytes(data)

if __name__=="__main__":
    catalog="https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?"
    params={"ra":67.02,"dec":13.54,"radius":0.245,"nDetections.gte":4,"pagesize":3000,
            "columns":"[objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag]"}
    (HERE/"ps1-catalog.csv").write_bytes(fetch(catalog+urlencode(params)))
    (HERE/"fits").mkdir(exist_ok=True)
    run=json.loads((HERE/"results.json").read_text())
    by_id={row["id"]:row["sha256"] for row in run["exposures"]}
    frames=json.loads((HERE/"exposures.json").read_text())
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(get_frame,[row for row in frames if row["state"]=="downloaded"]))
