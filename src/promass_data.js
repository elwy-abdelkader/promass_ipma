// ===== Data and functions from ProMass2 (elwy-abdelkader/ProMass2) =====
const RES = {
  A:71.079,C:103.139,D:115.088,E:129.115,F:147.177,G:57.052,H:137.142,
  I:113.16,K:128.175,L:113.16,M:131.193,N:114.104,P:97.117,Q:128.131,
  R:156.189,S:87.078,T:101.105,V:99.133,W:186.214,Y:163.176
};
const NCAA=[["155.16","pyrazolyl alanine (pa)"],["234.05","3Brpa"],["281.05","3Ipa"],["189.6","3Clpa"],["180.17","3CNpa"],["200.15","3NO2pa"],["205.217","4-AzaTrp (4AW)"],["229.239","4-CN-Trp"],["205.217","5-AzaTrp (5AW)"],["229.239","5-CN-Trp"],["359.256","5FAzoF"],["205.217","6-AzaTrp (6AW)"],["229.239","6-CN-Trp"],["205.217","7-AzaTrp (7AW)"],["229.239","7-CN-Trp"],["301.350","AAPF"],["207.229","AcetylPhe (AcF)"],["180.207","AminoPhe (AmF)"],["206.205","AzidoPhe (AzF)"],["243.266","BiPyridylAla (BPyA)"],["246.307","BocLys (BocK)"],["221.019","benzoxaboroleAla (BenzoxBoA)"],["209.008","BoronoPhe (BoF)"],["248.045","BoronoTrp (BoW)"],["241.070","BoronoPhenylCys (BoPC)"],["283.125","BromoTrp (BrW)"],["263.27","CBDS"],["233.190","CF3Phe (CF3F)"],["249.189","CF3Tyr (CF3Y)"],["238.671","ChloroTrp (ClW)"],["263.249","Coumarin (Hco)"],["190.202","CyanoPhe (CNF)"],["191.190","mCyanoPyridylAla (mCNP)"],["191.190","pCyanoPyridylAla (pCNP)"],["266.238","CysCF3"],["223.250","CysCNP"],["224.238","CysCNPym"],["231.215","DCPN1"],["201.173","DiFluoroPhe (F2F)"],["217.172","DiFluoroTyr (F2Y)"],["189.214","EthynylPhe"], ["235.615","F2ClF"],["243.30","FetPhC"],["183.182","FluoroPhe (FF)"],["222.219","FluoroTrp (FW)"],["199.181","FluoroTyr (FY)"],["232.239","FormylTrp (CHOW)"],["-21.04","GFP Chromophore (−H5O)"],["316.328","H-Cys(DMNB)"],["220.228","HydroxyTrp (OHW)"],["262.265","MeCOOW"],["234.255","MethoxyTrp (MeOW)"],["179.219","MethylPhe (mF)"],["267.201","NBDO"],["330.17","NBDSe"],["249.23","NitroTrp (NO2W)"],["256.276","oNBCys"],["303.19","oNBSec"],["255.144","PentaFluoroPhe (F5F)"],["340.16","PF7"],["185.072","PhosphoSer (pSer)"],["199.099","PhosphoThr (pThr)"],["219.240","PropargylTyr (ProY)"],["-23.05","RFP Chromophore (−H7O)"],["168.07","Selenocysteine (Sec)"],["291.236","SF5"],["261.248","SulfoTyr (SO3Y)"],["237.299","tBuTyr (tBuY)"],["242.198","TFALys (TFAK)"],["276.408","TMSLys (TMSK)"],["275.424","TMSNLys (TMSNK)"],["219.163","TriFluoroPhe (F3F)"]];
const SMILES_DB = {
  // added in promass_ipma (structures checked against the table masses, |Δ| ≤ 0.02 Da)
  "TMSLys (TMSK)": "N[C@@H](CCCCNC(=O)OC[Si](C)(C)C)C(=O)O",
  "TMSNLys (TMSNK)": "N[C@@H](CCCCNC(=O)NC[Si](C)(C)C)C(=O)O",
  "benzoxaboroleAla (BenzoxBoA)": "N[C@@H](Cc1ccc2B(O)OCc2c1)C(=O)O",
  "Coumarin (Hco)": "N[C@@H](CCc1cc(=O)oc2cc(O)ccc12)C(=O)O",
  "oNBSec": "N[C@@H](C[Se]Cc1ccccc1[N+](=O)[O-])C(=O)O",
  "NBDO": "N[C@@H](CNc1ccc([N+](=O)[O-])c2nonc12)C(=O)O",
  "FetPhC": "N[C@@H](CSc1ccc(CCF)cc1)C(=O)O",
  "3Brpa": "O=C(O)[C@H](CN1C=CC(Br)=N1)N",
  "3Clpa": "O=C(O)[C@H](CN1C=CC(Cl)=N1)N",
  "3Ipa": "O=C(O)[C@H](CN1C=CC(I)=N1)N",
  "pyrazolyl alanine (pa)": "O=C(O)[C@H](CN1C=CC=N1)N",
  "3CNpa":                 "O=C(O)[C@H](CN1C=CC(C#N)=N1)N",
  "3NO2pa":                "O=C([C@@H](N)CN1C=CC([N+]([O-])=O)=N1)O",
  "5FAzoF":                "N[C@H](C(O)=O)Cc1ccc(/N=N/c2c(F)c(F)c(F)c(F)c2F)cc1",
  "AcetylPhe (AcF)":       "CC(=O)c1ccc(C[C@@H](N)C(=O)O)cc1",
  "AminoPhe (AmF)":        "N[C@@H](Cc1ccc(N)cc1)C(=O)O",
  "4-AzaTrp (4AW)":         "O=C(O)[C@H](CC1=CNC2=CC=CN=C12)N",
  "5-AzaTrp (5AW)":         "O=C(O)[C@H](CC1=CNC2=CC=NC=C12)N",
  "6-AzaTrp (6AW)":         "O=C(O)[C@H](CC1=CNC2=CN=CC=C12)N",
  "7-AzaTrp (7AW)":         "O=C(O)[C@H](CC1=CNC2=NC=CC=C12)N",
  "AzidoPhe (AzF)":        "N[C@@H](Cc1ccc([N-]=[N+]=[N])cc1)C(=O)O",
  "BiPyridylAla (BPyA)":   "N[C@H](C(O)=O)Cc1cc(c2ccccn2)ncc1",
  "BocLys (BocK)":         "CC(C)(C)OC(=O)NCCCC[C@@H](N)C(=O)O",
  "BoronoPhe (BoF)":       "N[C@@H](Cc1ccc(B(O)O)cc1)C(=O)O",
  "BoronoTrp (BoW)":       "O=C([C@@H](N)CC1=CNC2=CC=C(C=C12)B(O)O)O",
  "BoronoPhenylCys (BoPC)": "N[C@@H](CSc1ccc(B(O)O)cc1)C(=O)O",
  "BromoTrp (BrW)":        "O=C(O)[C@H](CC1=CNC2=C(Br)C=CC=C12)N",
  "ChloroTrp (ClW)":       "O=C(O)[C@H](CC1=CNC2=C(Cl)C=CC=C12)N",
  "Coumarin (HCo)":        "N[C@@H](CCc(cc(=O)o1)c2c1cc(O)cc2)C(O)=O",
  "CyanoPhe (CNF)":        "N[C@@H](Cc1ccc(C#N)cc1)C(=O)O",
  "mCyanoPyridylAla (mCNP)": "N[C@H](C(O)=O)Cc1ccnc(C#N)c1",
  "pCyanoPyridylAla (pCNP)": "N[C@H](C(O)=O)Cc1ccc(C#N)nc1",
  "4-CN-Trp":               "O=C(O)[C@H](CC1=CNC2=CC=CC(C#N)=C12)N",
  "5-CN-Trp":               "O=C(O)[C@H](CC1=CNC2=CC=C(C#N)C=C12)N",
  "6-CN-Trp":               "O=C(O)[C@H](CC1=CNC2=CC(C#N)=CC=C12)N",
  "7-CN-Trp":               "O=C(O)[C@H](CC1=CNC2=C(C#N)C=CC=C12)N",
  "CysCF3":                "N[C@H](C(O)=O)CSC1=CC(C(F)(F)F)=CC=N1",
  "CysCNP":                "N[C@H](C(O)=O)CSC1=CC(C#N)=CC=N1",
  "CysCNPym":              "N[C@H](C(O)=O)CSC1=NC(C#N)=CC=N1",
  "DiFluoroPhe (F2F)":     "N[C@H](C(O)=O)Cc1cc(F)cc(F)c1",
  "DiFluoroTyr (F2Y)":     "N[C@H](C(O)=O)Cc1cc(F)c(O)c(F)c1",
  "EthynylPhe":            "N[C@H](C(O)=O)Cc1ccc(C#C)cc1",
  "F2ClF":                 "N[C@H](C(O)=O)Cc1cc(F)c(Cl)c(F)c1",
  "FluoroPhe (FF)":        "N[C@@H](Cc1ccc(F)cc1)C(=O)O",
  "FluoroTrp (FW)":        "O=C(O)[C@H](CC1=CNC2=C(F)C=CC=C12)N",
  "FluoroTyr (FY)":        "N[C@@H](Cc1ccc(O)c(F)c1)C(=O)O",
  "FormylTrp (CHOW)":      "O=C(O)[C@H](CC1=CNC2=C(C=O)C=CC=C12)N",
  "H-Cys(DMNB)":           "N[C@@H](CSCc1cc(OC)c(OC)cc1[N+](=O)[O-])C(=O)O",
  "HydroxyTrp (OHW)":      "O=C(O)[C@H](CC1=CNC2=C(O)C=CC=C12)N",
  "MethoxyTrp (MeOW)":     "O=C(O)[C@H](CC1=CNC2=C(OC)C=CC=C12)N",
  "MeCOOW":                "O=C(O)[C@H](CC1=CNC2=C(C(OC)=O)C=CC=C12)N",
  "MethylPhe (mF)":        "N[C@@H](Cc1ccc(C)cc1)C(=O)O",
  "NitroTrp (NO2W)":       "O=C(O)[C@H](CC1=CNC2=C([N+]([O-])=O)C=CC=C12)N",
  "oNBCys":                "N[C@@H](CSCc1ccccc1[N+](=O)[O-])C(=O)O",
  "PentaFluoroPhe (F5F)":  "N[C@@H](Cc1c(F)c(F)c(F)c(F)c1F)C(=O)O",
  "SF5":                   "N[C@H](C(O)=O)Cc1ccc(S(F)(F)(F)(F)F)cc1",
  "PhosphoSer (pSer)":     "N[C@@H](COP(=O)(O)O)C(=O)O",
  "PhosphoThr (pThr)":     "C[C@@H](OP(=O)(O)O)[C@@H](N)C(=O)O",
  "PropargylTyr (ProY)":   "N[C@@H](Cc1ccc(OCC#C)cc1)C(=O)O",
  "Selenocysteine (Sec)":  "N[C@@H](C[SeH])C(=O)O",
  "SulfoTyr (SO3Y)":       "N[C@@H](Cc1ccc(OS(=O)(=O)O)cc1)C(=O)O",
  "tBuTyr (tBuY)":         "N[C@@H](Cc1ccc(OC(C)(C)C)cc1)C(=O)O",
  "TFALys (TFAK)":         "N[C@@H](CCCCNC(=O)C(F)(F)F)C(=O)O",
  "CF3Phe (CF3F)":         "N[C@@H](Cc1ccc(C(F)(F)F)cc1)C(=O)O",
  "CF3Tyr (CF3Y)":         "N[C@H](C(O)=O)Cc1ccc(OC(F)(F)F)cc1",
  "TriFluoroPhe (F3F)":    "N[C@@H](Cc1cc(F)c(F)c(F)c1)C(O)=O",
};
const CANON_EXT = { W: 5500, Y: 1490 };
const NCAA_EXT = {
  "4-CN-Trp":        [{wl:280, eps:2304}, {wl:305, eps:6041}],
  "5-CN-Trp":        [{wl:280, eps:4835}],
  "6-CN-Trp":        [{wl:280, eps:5940}],
  "7-CN-Trp":        [{wl:280, eps:3064}, {wl:305, eps:8289}],
  "4-AzaTrp (4AW)":  [{wl:280, eps:6209}, {wl:290, eps:7364}],
  "5-AzaTrp (5AW)":  [{wl:280, eps:2407}],
  "6-AzaTrp (6AW)":  [{wl:280, eps:1116}, {wl:325, eps:2611}],
  "7-AzaTrp (7AW)":  [{wl:280, eps:6453}, {wl:290, eps:7541}],
  "CBDS":  [{wl:280, eps:11736}, {wl:430, eps:5390}],
  "NBDO":  [{wl:280, eps:1589}, {wl:470, eps:17833}],
  "NBDSe":  [{wl:3172, eps:11736}, {wl:490, eps:13457}]
};
function calcPi(seq) {
  const cnt = {D:0,E:0,C:0,H:0,K:0,R:0,Y:0};
  for (const a of seq) { if (cnt.hasOwnProperty(a)) cnt[a]++; }
  const pKaN=8.0, pKaC=3.1;
  const pKa = {D:3.9, E:4.1, C:8.3, H:6.0, K:10.5, R:12.5, Y:10.1};
  function charge(pH) {
    let q = 1/(1+Math.pow(10,pH-pKaN))          // N-term
            + cnt.H/(1+Math.pow(10,pH-pKa.H))
            + cnt.K/(1+Math.pow(10,pH-pKa.K))
            + cnt.R/(1+Math.pow(10,pH-pKa.R))
            - 1/(1+Math.pow(10,pKaC-pH))         // C-term
            - cnt.D/(1+Math.pow(10,pKa.D-pH))
            - cnt.E/(1+Math.pow(10,pKa.E-pH))
            - cnt.C/(1+Math.pow(10,pKa.C-pH))
            - cnt.Y/(1+Math.pow(10,pKa.Y-pH));
    return q;
  }
  let lo=0, hi=14;
  for (let i=0;i<200;i++) { const mid=(lo+hi)/2; charge(mid)>0?lo=mid:hi=mid; }
  return ((lo+hi)/2).toFixed(2);
}
function calcExt(seq) {
  let W=0,Y=0,C=0;
  for (const a of seq) { if(a==='W')W++; else if(a==='Y')Y++; else if(a==='C')C++; }
  const reduced  = W*5500 + Y*1490;
  const oxidized = reduced + Math.floor(C/2)*125;
  return {reduced, oxidized};
}
