#!/usr/bin/env python3
"""_stray_n55.py — helper for verify_manuscript_numbers.sh.

Counts mentions of "N = 55" in the main text that are NOT the Participants paragraph explaining
that an earlier version reported that sample size. Prints the count on stdout and
any offending context on stderr.
"""
import io, re, sys

s = io.open(sys.argv[1], encoding="utf-8").read()
s = re.sub(r"<!--.*?-->", "", s, flags=re.S)
hits = re.findall(r".{0,60}\*N\* = 55.{0,40}", s, re.S)
stray = [h for h in hits if "An earlier version reported" not in h]
print(len(stray))
for h in stray:
    print("      " + " ".join(h.split()), file=sys.stderr)
