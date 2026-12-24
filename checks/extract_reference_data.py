"""extract_reference_data.py -- writes the two reference files that designs/base/accept_continual.R and accept_cobe.R compare with.
The reference values are simulation results that the authors saved in public databases. The databases are not part of this repository.
Get them first:
  git clone https://github.com/ISIDLSHTM/Model_Size_Selection external/Model_Size_Selection
  git clone https://github.com/ISIDLSHTM/CoBeDOA_Data external/CoBeDOA_Data
Usage, from the repository root: python3 checks/extract_reference_data.py [folder with the two clones]"""
import csv, os, sqlite3, sys
X = sys.argv[1] if len(sys.argv) > 1 else "external"
O = "designs/base/"
KEEP = [m + a for m in ("Sig", "Peak", "Weight") for a in ("CRMBalanced_2", "CRMExploit", "_3_Stage_SoftMax")]
KEEP += ["Sig_Uniform_30", "Peaking_Uniform_30", "Weight_Uniform_30"]              # the 12 approaches with 30 participants

def write(path, head, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(head); n = 0
        for r in rows:
            w.writerow(r); n += 1
    print(path, n, "rows")

def db(*names):                       # the folder may carry the suffix -main when it was downloaded as a zip file
    for a in names:
        if os.path.exists(os.path.join(X, a)):
            return sqlite3.connect(os.path.join(X, a))
    sys.exit("Not found in " + X + ": " + names[0])

c = db("Model_Size_Selection/PublishedData/_PublishedData - Copy.db", "Model_Size_Selection-main/PublishedData/_PublishedData - Copy.db")
write(O + "continual_published_n30.csv", ["scenario_id", "approach_id", "pred_optimal", "pred_optimal_response", "average_utility"],
      c.execute("SELECT scenario_id, approach_id, pred_optimal, pred_optimal_response, average_utility FROM experiments WHERE approach_id IN (%s)" % ", ".join("'%s'" % k for k in KEEP)))
c = db("CoBeDOA_Data/__Objective_1_Database.db", "CoBeDOA_Data-main/__Objective_1_Database.db")
write(O + "cobe_ref/Objective_1_cobe_individuals.csv", ["method", "env", "exp", "ind", "util_at_pred", "pred_dose", "dose", "eff"],
      c.execute("SELECT e.method_name, e.environment_name, i.experiment_id, i.individual_number, i.actual_utility_at_predicted, i.predicted_optimal_dose, "
                "i.dose, i.efficacy FROM individuals i JOIN experiments e ON i.experiment_id = e.experiment_id WHERE e.method_name = 'CoBe'"))
