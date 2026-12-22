"""Small, explicit download helpers for public chemical/structure databases."""

from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import quote

import requests

from .common import PrepError, safe_name

USER_AGENT = "protein-ligand-prep-pipeline/0.1 (open-source student research tool)"
TIMEOUT = 30


def _get_json(url: str) -> dict:
    try:
        response = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=TIMEOUT)
        response.raise_for_status()
        return response.json()
    except (requests.RequestException, ValueError) as exc:
        raise PrepError(f"Download failed for {url}: {exc}") from exc


def _post_json(url: str, data: dict) -> dict:
    try:
        response = requests.post(
            url, data=data, headers={"User-Agent": USER_AGENT}, timeout=TIMEOUT
        )
        response.raise_for_status()
        return response.json()
    except (requests.RequestException, ValueError) as exc:
        raise PrepError(f"Download failed for {url}: {exc}") from exc


def _download(url: str, destination: Path) -> Path:
    destination.parent.mkdir(parents=True, exist_ok=True)
    try:
        with requests.get(
            url, headers={"User-Agent": USER_AGENT}, timeout=TIMEOUT, stream=True
        ) as response:
            response.raise_for_status()
            with destination.open("wb") as handle:
                for chunk in response.iter_content(chunk_size=1024 * 128):
                    if chunk:
                        handle.write(chunk)
    except requests.RequestException as exc:
        raise PrepError(f"Download failed for {url}: {exc}") from exc
    if destination.stat().st_size == 0:
        raise PrepError(f"Downloaded an empty file from {url}")
    return destination


def pubchem_ligand(namespace: str, identifier: str) -> tuple[str, str, dict]:
    """Return (name, isomeric SMILES, metadata) from PubChem PUG REST."""

    if namespace not in {"cid", "name", "inchi"}:
        raise PrepError("PubChem namespace must be cid, name, or inchi")
    properties = "SMILES,ConnectivitySMILES,InChI,MolecularFormula,Title"
    if namespace == "inchi":
        # InChI strings contain characters that PubChem requires via POST.
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchi/"
            f"property/{properties}/JSON"
        )
        data = _post_json(url, {"inchi": identifier})
    else:
        encoded = quote(identifier, safe="")
        url = (
            "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
            f"{namespace}/{encoded}/property/{properties}/JSON"
        )
        data = _get_json(url)
    properties = data.get("PropertyTable", {}).get("Properties", [])
    if not properties:
        raise PrepError(f"No PubChem compound found for {namespace}={identifier!r}")
    if len(properties) > 1:
        raise PrepError(
            f"PubChem returned {len(properties)} compounds for {identifier!r}. "
            "Use a specific PubChem CID instead of an ambiguous name."
        )
    record = properties[0]
    # PubChem renamed IsomericSMILES -> SMILES and CanonicalSMILES ->
    # ConnectivitySMILES; accept both response schemas.
    smiles = (
        record.get("SMILES")
        or record.get("IsomericSMILES")
        or record.get("ConnectivitySMILES")
        or record.get("CanonicalSMILES")
    )
    if not smiles:
        raise PrepError(f"PubChem record for {identifier!r} has no SMILES")
    cid = record.get("CID", identifier)
    title = record.get("Title") or f"pubchem_{cid}"
    return safe_name(f"{title}_CID{cid}"), smiles, {"source": "PubChem", "cid": cid, **record}


def chembl_ligand(chembl_id: str) -> tuple[str, str, dict]:
    """Return (name, canonical SMILES, metadata) from the ChEMBL API."""

    chembl_id = chembl_id.strip().upper()
    if not re.fullmatch(r"CHEMBL\d+", chembl_id):
        raise PrepError("ChEMBL ID should look like CHEMBL25")
    url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json"
    data = _get_json(url)
    structures = data.get("molecule_structures") or {}
    smiles = structures.get("canonical_smiles")
    if not smiles:
        raise PrepError(f"ChEMBL record {chembl_id} has no canonical SMILES")
    name = data.get("pref_name") or chembl_id
    return (
        safe_name(f"{name}_{chembl_id}"),
        smiles,
        {
            "source": "ChEMBL",
            "chembl_id": chembl_id,
            "standard_inchi": structures.get("standard_inchi"),
            "standard_inchi_key": structures.get("standard_inchi_key"),
        },
    )


def download_rcsb(pdb_id: str, output_dir: Path, *, fmt: str = "pdb") -> Path:
    pdb_id = pdb_id.strip().upper()
    if not re.fullmatch(r"[A-Za-z0-9]{4}", pdb_id):
        raise PrepError("RCSB PDB ID should be four characters, for example 1IEP")
    if fmt not in {"pdb", "cif"}:
        raise PrepError("RCSB format must be pdb or cif")
    return _download(
        f"https://files.rcsb.org/download/{pdb_id}.{fmt}",
        output_dir / f"{pdb_id}.{fmt}",
    )


def download_alphafold(uniprot_accession: str, output_dir: Path) -> Path:
    accession = uniprot_accession.strip().upper()
    if not re.fullmatch(r"[A-Z0-9-]{6,15}", accession):
        raise PrepError("UniProt accession should look like P00533")
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
    data = _get_json(api_url)
    records = data if isinstance(data, list) else [data]
    if not records:
        raise PrepError(f"No AlphaFold DB model found for UniProt {accession}")
    record = records[0]
    url = record.get("pdbUrl") or record.get("cifUrl")
    if not url:
        raise PrepError(f"AlphaFold DB record for {accession} has no PDB/mmCIF URL")
    suffix = ".cif" if url.endswith(".cif") else ".pdb"
    return _download(url, output_dir / f"AF-{accession}{suffix}")
