"""
Helper script listing official NCBI GEO FTP matrix/supplementary URLs and DepMap 24Q4 / CTRPv2 endpoints.
Run with `--print-urls` to inspect all public download endpoints.
"""
import argparse

GEO_SERIES = [
    "GSE75299",
    "GSE103687",
    "GSE103688",
    "GSE249718",
    "GSE287972",
    "GSE196434",
    "GSE77940",
    "GSE116237",
    "GSE72056",
    "GSE288791",
]

DEPMAP_24Q4_DOI = "https://doi.org/10.25452/figshare.plus.27993248.v1"
CTRP_PORTAL_URL = "https://ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/"


def geo_suppl_url(gse: str) -> str:
    prefix = gse[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--print-urls", action="store_true", default=True)
    _ = ap.parse_args()
    print("DepMap Public 24Q4:", DEPMAP_24Q4_DOI)
    print("CTRPv2 Portal:     ", CTRP_PORTAL_URL)
    for gse in GEO_SERIES:
        print(f"{gse:10s} -> {geo_suppl_url(gse)}")
