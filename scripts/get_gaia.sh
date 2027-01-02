#!/bin/bash
# Gaia DR4 variable AGN and visit map for scripts 45 and 46. Usage: get_gaia.sh OUTDIR PYTHON. The archive stops at 50,000 rows per request without an error, hence 192 parts and the count check.
set -u; O=$1; PY=$2; mkdir -p "$O/agn" "$O/scan"; export O T="https://gea.esac.esa.int/tap-server/tap/sync"
ask(){ curl -sS -m 110 -f -G "$T" -d REQUEST=doQuery -d LANG=ADQL -d FORMAT=csv --data-urlencode "QUERY=$1" -o "$2.part" && mv "$2.part" "$2"; }
one(){ k=$1; i=$2; N=192; [ $k = scan ] && N=48; S=$((12*4**12*2**35/N)); a=$((i*S)); b=$((a+S)); f="$O/$k/$(printf %03d $i).csv"; [ -s "$f" ] && return
 if [ $k = agn ]; then Q="SELECT g.source_id,g.l,g.b,g.phot_g_mean_mag,g.phot_bp_mean_mag,g.phot_rp_mean_mag,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.pmra_pmdec_corr,g.parallax,g.parallax_error,g.astrometric_matched_transits,g.phot_g_n_obs,q.redshift_qsoc,q.flags_qsoc,v.fractional_variability_g,v.structure_function_index,v.qso_variability,v.non_qso_variability,q.vari_agn_membership_score,q.classprob_dsc_combmod_quasar FROM gaiadr4.vari_agn AS v JOIN gaiadr4.gaia_source AS g ON g.source_id=v.source_id LEFT JOIN gaiadr4.qso_candidates AS q ON q.source_id=v.source_id WHERE v.source_id>=$a AND v.source_id<$b"
 else Q="SELECT source_id/8796093022208 AS h, COUNT(*) AS n, AVG(CAST(phot_g_n_obs AS DOUBLE PRECISION)) AS nobs, AVG(CAST(astrometric_matched_transits AS DOUBLE PRECISION)) AS nt, AVG(CAST(visibility_periods_used AS DOUBLE PRECISION)) AS nv FROM gaiadr4.gaia_source WHERE source_id>=$a AND source_id<$b AND phot_g_mean_mag>18 AND phot_g_mean_mag<20 AND MOD(random_index,10)=0 GROUP BY h"; fi
 for t in 1 2 3 4 5; do ask "$Q" "$f" && return; sleep 5; done; echo "failed: $k $i"; }
export -f ask one; (for i in $(seq 0 47); do echo scan $i; done; for i in $(seq 0 191); do echo agn $i; done) | xargs -P 3 -L1 bash -c 'one $0 $1'
ask "SELECT source_id/$((12*4**12*2**35/192)) AS c, COUNT(*) AS n FROM gaiadr4.vari_agn GROUP BY c" "$O/ref.csv"
"$PY" -I - "$O" <<'P'
import glob, sys, numpy as np
R = sys.argv[1]; rd = lambda f, **k: np.atleast_2d(np.genfromtxt(f, delimiter=",", skip_header=1, **k)); ref = {int(a): int(b) for a, b in rd(f"{R}/ref.csv")}; F = sorted(glob.glob(f"{R}/agn/*.csv")); assert len(F) == 192, "parts missing"; X = []
for f in F:
    x = rd(f, usecols=(1, 2, 3, 4, 5, 13, 14, 15, 22, 6, 7, 8, 9, 10, 11, 12)); i = int(f[-7:-4]); x = x if x.size else np.zeros((0, 16)); X.append(x); assert ref.get(i, 0) - len(x) < 20, f"part {i} incomplete: {len(x)} of {ref.get(i, 0)}"
d = np.concatenate(X); a, b, g = d[:, 9] / d[:, 11], d[:, 10] / d[:, 12], d[:, 13]; np.save(f"{R}/agn.npy", np.column_stack([d[:, :9], np.sqrt((a * a + b * b - 2 * a * b * g) / (1 - g * g)), (d[:, 14] + .046) / d[:, 15]])); np.save(f"{R}/scan.npy", np.concatenate([rd(f) for f in sorted(glob.glob(f"{R}/scan/*.csv"))])); print(len(d), "objects")
P
