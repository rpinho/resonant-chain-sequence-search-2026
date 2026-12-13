#!/bin/bash
# Download the four catalogue tables (FREEZE.md section 2) into data/raw/ and record sha256.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/raw
T=https://exoplanetarchive.ipac.caltech.edu/TAP/sync
q() { curl -sS --fail "$T" --data-urlencode "query=$2" --data-urlencode "format=csv" -o "data/raw/$1"; }
q pscomppars.csv "select pl_name,hostname,tic_id,sy_pnum,pl_letter,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbperlim,pl_orbper_reflink,pl_controv_flag,discoverymethod,disc_facility,tran_flag,cb_flag from pscomppars"
q ps.csv "select pl_name,hostname,default_flag,pl_refname,pl_orbper,pl_orbpererr1,pl_orbpererr2,pl_orbperlim,soltype,pl_controv_flag from ps where pl_orbper is not null"
q cumulative.csv "select kepid,kepoi_name,kepler_name,koi_disposition,koi_pdisposition,koi_score,koi_count,koi_num_transits,koi_period,koi_period_err1,koi_period_err2,koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec from cumulative"
curl -sS --fail -o data/raw/toi_exofop.csv "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
{ echo "# downloaded $(date -u +%Y-%m-%dT%H:%M:%SZ)"; for f in pscomppars.csv ps.csv cumulative.csv toi_exofop.csv; do
  echo "$(shasum -a 256 data/raw/$f | cut -d' ' -f1)  $f  rows=$(($(wc -l < data/raw/$f)-1))"; done; } > data/raw/MANIFEST.txt
cat data/raw/MANIFEST.txt
