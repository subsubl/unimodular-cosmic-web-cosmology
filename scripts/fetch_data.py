"""
Automated dataset fetcher and SHA-256 verifier for Phase A verification.
Downloads public datasets directly from upstream Zenodo, GitHub, and Harvard TDC
endpoints without requiring Git LFS.
"""
import hashlib
import os
import subprocess
import tarfile
import urllib.request
import numpy as np

EXPECTED_SHA256 = {
    "data/zenodo_12729746/full_input.csv": "b154dbabab083ed4b2c3bc4dcf80d19bf713c5c8e0bb6fbf412a25e9b453df61",
    "data/zenodo_12729746/PP_1690_COVd.txt": "3dd8a806d3528dbadffb2c53d658bb0cef046f706094a9ff4dffbad1b026a33f",
    "data/2mrs/2mrs_v240.tgz": "bdcde897dc888e3ecc4123064de47dd15e8d7a7f3fc714d1f379bdde8b70042d",
    "data/planck2018/COM_PowerSpect_CMB-TT-binned_R3.01.txt": "ed2b8b51b033e668e661f6cf4eb7705f15bcaf358189dfc4a4481cc7020130cd",
    "data/planck2018/COM_PowerSpect_CMB-TE-binned_R3.02.txt": "191a588f9000885e931739ddb4f88717c29f79a45abd337837dac8032aed0137",
    "data/planck2018/COM_PowerSpect_CMB-EE-binned_R3.02.txt": "bd30fc1121c0d1c2e1a6ac997b30ac14ea1fdd42bc91ecc40d594c00463ffdb2",
    "data/union3/lcparam_full.txt": "a840fe71c606bda11b869dbfcacc21c0199a5dc393f3790d10a7b58de97deae7",
    "data/union3/mag_covmat.txt": "64c79abd24bf5154bc1e38ad0c031e31dd6247cdcc5ca930829698169809a146",
}

DOWNLOADS = [
    (
        "https://zenodo.org/api/records/12729746/files/full_input.csv/content",
        "data/zenodo_12729746/full_input.csv",
    ),
    (
        "https://zenodo.org/api/records/12729746/files/PP_1690_COVd.txt/content",
        "data/zenodo_12729746/PP_1690_COVd.txt",
    ),
    (
        "http://tdc-www.harvard.edu/2mrs/2mrs_v240.tgz",
        "data/2mrs/2mrs_v240.tgz",
    ),
    (
        "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TT-binned_R3.01.txt",
        "data/planck2018/COM_PowerSpect_CMB-TT-binned_R3.01.txt",
    ),
    (
        "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-TE-binned_R3.02.txt",
        "data/planck2018/COM_PowerSpect_CMB-TE-binned_R3.02.txt",
    ),
    (
        "https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/COM_PowerSpect_CMB-EE-binned_R3.02.txt",
        "data/planck2018/COM_PowerSpect_CMB-EE-binned_R3.02.txt",
    ),
    (
        "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/lcparam_full.txt",
        "data/union3/lcparam_full.txt",
    ),
    (
        "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/mag_covmat.txt",
        "data/union3/mag_covmat.txt",
    ),
]

GIT_REPOS = [
    ("https://github.com/CobayaSampler/bao_data.git", "data/bao_data"),
    (
        "https://github.com/antosft/SNe-PantheonPlus-Analysis.git",
        "data/SNe-PantheonPlus-Analysis",
    ),
    ("https://github.com/des-science/DES-SN5YR.git", "data/des_sn5yr/repo"),
]


def sha256_file(path, chunk_size=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def main():
    os.makedirs("data", exist_ok=True)
    for url, dest_dir in GIT_REPOS:
        if os.path.isdir(dest_dir):
            print(f"[skip] {dest_dir} already exists")
        else:
            print(f"[clone] {url} -> {dest_dir}")
            subprocess.run(["git", "clone", "--depth", "1", url, dest_dir], check=True)

    for url, dest_path in DOWNLOADS:
        os.makedirs(os.path.dirname(dest_path), exist_ok=True)
        if os.path.exists(dest_path):
            print(f"[skip] {dest_path} already exists")
        else:
            print(f"[download] {url} -> {dest_path}")
            urllib.request.urlretrieve(url, dest_path)

        digest = sha256_file(dest_path)
        expected = EXPECTED_SHA256[dest_path]
        if digest != expected:
            raise RuntimeError(
                f"SHA-256 mismatch for {dest_path}: got {digest}, expected {expected}"
            )
        print(f"[ok] {dest_path} SHA-256 verified ({digest[:12]}...)")

    mrs_done = "data/2mrs/catalog/2mrs_1175_done.dat"
    if not os.path.exists(mrs_done):
        print("[extract] data/2mrs/2mrs_v240.tgz -> data/2mrs/")
        with tarfile.open("data/2mrs/2mrs_v240.tgz", "r:gz") as tar:
            tar.extractall("data/2mrs")

    covd_txt = "data/zenodo_12729746/PP_1690_COVd.txt"
    covd_npy = "data/zenodo_12729746/PP_1690_COVd.npy"
    if os.path.exists(covd_txt) and not os.path.exists(covd_npy):
        print(f"[cache] Converting {covd_txt} -> {covd_npy}...")
        np.save(covd_npy, np.loadtxt(covd_txt))
    print("[done] All datasets downloaded, verified, and cached.")


if __name__ == "__main__":
    main()
