import re
import sys
I=sys.argv[1]+"/"  # folder with the inputs written by make_inputs.py
def var(src, name, basis, fn, ratio):
    t=open(I+src+".inp").read()
    t=re.sub(r"PROJECT \S+","PROJECT "+name,t)
    t=re.sub(r"BASIS_SET (\S+-GTH\S*)", lambda m: "BASIS_SET "+basis, t)
    t=re.sub(r"(    BASIS_SET_FILE_NAME \S+\n)+", f"    BASIS_SET_FILE_NAME {fn}\n",t,count=1)
    if "RI_RS" in t:
        t=re.sub(r"\n *(MAX_ITER|RS_AO_RATIO) \d+","",t)
        if ratio: t=re.sub(r"(&GRID_OPTIMIZATION\n)", rf"\1            RS_AO_RATIO {ratio}\n",t)
    open(I+name+".inp","w").write(t)
for b,fn,s in (("SZV-GTH","GTH_BASIS_SETS","szv"),("DZVP-GTH","GTH_BASIS_SETS","dzvp"),("TZVP-GTH","GTH_BASIS_SETS","tzvp")):
    for l,r in (("exact",None),("r7",None),("r12",12),("r20",20)):
        var("w17_exact" if l=="exact" else "w17_r7", f"w17{s}_{l}", b, fn, r)
