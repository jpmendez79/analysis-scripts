#!/usr/bin/env bash
# Decode a flat index "seq" into grid indices (i, j, k), then into the
# bin-center parameter values (dm2, ttt, g2) as decimals.
#
#   k = seq % Nk            -> ig2
#   j = (seq / Nk) % Nj     -> idm2
#   i = seq / (Nj * Nk)     -> ittt
#
#   center(idx, n, lo, hi) = lo + (idx + 0.5) * (hi - lo) / n
#   dm2 = 10^center(idm2, NUM_dm2, -1, 2)      (log-spaced)
#   ttt = 10^center(ittt, NUM_ttt, -3, 0)      (log-spaced)
#   g2  =    center(ig2,  NUM_g2,  0, 4*pi)    (linear)
#
# Usage:
#   ./decode_seq.sh 12345                          # seq as an argument
#   awk '{print $1}' data.txt | ./decode_seq.sh    # seq(s) from stdin

NUM_ttt=60   # Ni
NUM_dm2=60   # Nj
NUM_g2=60    # Nk

decode() {
	awk -v Ni="$NUM_ttt" -v Nj="$NUM_dm2" -v Nk="$NUM_g2" '
	function center(idx, n, lo, hi) { return lo + (idx + 0.5) * (hi - lo) / n }
	BEGIN { pi = atan2(0, -1) }
	$1 ~ /^[0-9]+$/ {
		seq = $1
		k = seq % Nk
		j = int(seq / Nk) % Nj
		i = int(seq / (Nj * Nk))
		if (i >= Ni) printf("warning: seq=%d gives i=%d >= Ni=%d\n", seq, i, Ni) > "/dev/stderr"

		ttt = 10 ^ center(i, Ni, -3, 0)
		dm2 = 10 ^ center(j, Nj, -1, 2)
		g2  = 10 ^ center(k, Nk, -3, 1)

		printf("seq=%d i=%d j=%d k=%d ttt=%.10g dm2=%.10g  g2=%.10g\n", seq, i, j, k, ttt, dm2, g2)
		next
	}
	NF { print "skipping non-integer: " $1 > "/dev/stderr" }
	'
}

if [[ $# -gt 0 ]]; then
	printf '%s\n' "$@" | decode
else
	decode
fi
