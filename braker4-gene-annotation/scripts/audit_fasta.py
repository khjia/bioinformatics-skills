#!/usr/bin/env python3
import sys
BASES="TCAG"; AAS="FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON={}; i=0
for a in BASES:
    for b in BASES:
        for c in BASES:
            CODON[a+b+c]=AAS[i]; i+=1

def read_fa(p):
    r=[];n=None;b=[]
    for line in open(p):
        if line.startswith(">"):
            if n is not None: r.append((n,"".join(b)))
            n=line[1:].split()[0];b=[]
        else: b.append(line.strip())
    if n is not None: r.append((n,"".join(b)))
    return r

def translate(s):
    return "".join(CODON.get(s[i:i+3],"X") for i in range(0,len(s),3))

def audit(cds_p, pep_p, min_aa=50):
    bad={"frame":0,"ambig":0,"no_start":0,"no_stop":0,"int_stop":0,"short":0,"pep_mismatch":0}
    cds=read_fa(cds_p); pep={n:s for n,s in read_fa(pep_p)}
    for n,s in cds:
        s=s.strip().upper(); aa=translate(s) if len(s)%3==0 else ""
        if len(s)%3: bad["frame"]+=1; continue
        if any(c not in "ACGT" for c in s): bad["ambig"]+=1; continue
        if not s.startswith("ATG"): bad["no_start"]+=1
        if not aa.endswith("*"): bad["no_stop"]+=1
        if "*" in aa[:-1]: bad["int_stop"]+=1
        if "X" in aa: bad["ambig"]+=1
        if len(aa)-1<min_aa: bad["short"]+=1
        t=aa[:-1] if aa.endswith("*") else aa
        if pep.get(n)!=t: bad["pep_mismatch"]+=1
    return len(cds), bad

if __name__=="__main__":
    cds_p, pep_p = sys.argv[1], sys.argv[2]
    n,bad = audit(cds_p,pep_p)
    print(f"  n={n} DEFECTS={sum(bad.values())} {bad}")
