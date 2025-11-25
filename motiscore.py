import sys
from optparse import OptionParser
import pandas as pd
import numpy as np


#Calc score without ranking cohort
def calcMOTIscore(input_cohort, reference_cohort, biomarkers: list, method="zscore", weights=None, use_sigmoid=False):
    """Calculates MOTIscore

    If input_cohort is not identical with reference_cohort, reference_cohort will be used to calculate z-scores only.
    """
    if weights is None: 
        weights = [1/len(biomarkers)] * len(biomarkers)
        
    data = input_cohort[biomarkers].copy().replace({True: 1, False: 0})
    ref_data = reference_cohort[biomarkers].copy().replace({True: 1, False: 0})

    if method == "minmax":
        data = ( data - ref_data.min() ) / ( ref_data.max() - ref_data.min() )
    elif method == "zscore":
        data = (data - ref_data.mean()) / ref_data.std()
    elif method == "raw":
        pass
    
    weighted_data = data.mul(weights, axis=1)

    
    score =  weighted_data.sum(axis=1)
    
    if use_sigmoid:
        score = 1/ (1 + np.exp(-score))
    return score




def main(argv):
    if len(argv) == 0:
        argv.append("--help")
    usage = "usage: python motiscore.py...."
    desc = "Calculate MOTIscores for a TSV file containing multiple biomarkers.."
    parser = OptionParser(usage=usage, description=desc)
    parser.add_option("--input_cohort", action="store", dest="input_cohort", type="string", default="-", help="TSV file with cohort for which MOTIscores are calculated.")
    parser.add_option("--subcohort", action="store", dest="subcohort", type="string", default="HUGO,RIAZ", help="Sub-cohort for which scores are calculated.")
    parser.add_option("--biomarkers", action="store", dest="biomarkers", type="string", default="TMB,MUT_RESP_PATHWAY,TRA_entropy,PDL1_EXPRESSION_CPM", help="Biomarkers to consider.")
    parser.add_option("--weights", action="store", dest="weights", type="string", default="0.345,0.208,0.320,0.127", help="Weights for every biomarker.")
    parser.add_option("--out",  action="store", dest="out", type="string", default="-", help="Output file with annotated scores.")
    
    (options, args) = parser.parse_args()
    
    input_cohort = pd.read_csv(options.input_cohort, sep="\t")
    if options.subcohort != "-" and not "," in options.subcohort:
        input_cohort = input_cohort[input_cohort["COHORT"] == options.subcohort]

    if "," in options.subcohort:
        cohorts = options.subcohort.split(",")
        input_cohort = input_cohort[input_cohort["COHORT"].isin(cohorts)]

    
    #Remove duplicate patients, keep highest TUMOR id
    if "COHORT" in input_cohort.columns:
        input_cohort = input_cohort.loc[input_cohort.groupby(["COHORT", "PATIENT"]).apply(lambda x: x.index.max()).values]
    else:
        input_cohort[["T_SID", "SEQ_NUMBER"]] = input_cohort["TUMOR"].str.split("_", expand=True)
        input_cohort["SEQ_NUMBER"] = input_cohort["SEQ_NUMBER"].astype(int)
        
        #Take higher RNA ID, otherwise take higher SEQ number of tumor
        input_cohort.sort_values("SEQ_NUMBER", ascending=False, inplace=True)
        input_cohort.sort_values("RNA", ascending=False, inplace=True)
        input_cohort.drop_duplicates(subset=["T_SID"], inplace=True)

        input_cohort.drop(columns=['T_SID', 'SEQ_NUMBER'],inplace=True)

    input_cohort.reset_index(inplace=True, drop=True)
    
    #NORMALIZE WEIGHTS
    weights = [float(i) for i in options.weights.split(",")]
    if sum(weights) != 1:
        const = sum(weights)
        weights = [ i/const for i in weights]
        
    biomarkers = options.biomarkers.split(",")
    
    input_cohort["MOTIscore"] = calcMOTIscore(input_cohort=input_cohort[biomarkers], reference_cohort=input_cohort[biomarkers],biomarkers=biomarkers, weights=weights, method="zscore", use_sigmoid=True)

    input_cohort.to_csv(options.out, sep="\t", index=False)

if __name__ == "__main__":
    main(sys.argv)