"""Rebuild indication-level ChEMBL 36 reference positives from a local SQLite file."""
from pathlib import Path
import re,sys,sqlite3
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
def save(x,name):
    out=ROOT/'outputs/reference'
    out.mkdir(exist_ok=True,parents=True)
    x.to_csv(out/(name+'.tsv'),sep='\t',index=False)
def disease(x):return '_'.join(str(x).casefold().split())
def main():
    u=pd.read_csv(ROOT/'tables/Table_S7_technical_readiness.tsv',sep='\t',keep_default_na=False)
    db=Path(sys.argv[1]).resolve()
    con=sqlite3.connect(db.as_uri()+'?mode=ro',uri=True)
    versions=pd.read_sql_query('SELECT * FROM version',con);save(versions,'chembl_database_versions')
    ind=pd.read_sql_query('SELECT md.chembl_id drug_id, md.pref_name drug_name, di.drugind_id,di.efo_id,di.efo_term,di.mesh_id,di.mesh_heading,di.max_phase_for_ind FROM drug_indication di JOIN molecule_dictionary md ON md.molregno=di.molregno',con)
    refs=pd.read_sql_query('SELECT drugind_id,ref_type,ref_id,ref_url FROM indication_refs',con);con.close()
    norm=lambda v:re.sub(r'[^a-z0-9]+',' ',str(v).casefold()).strip()
    labels=u[['disease_id']].drop_duplicates().assign(match_name=lambda x:x.disease_id.map(norm))
    aliases=pd.concat([ind.assign(match_name=ind.efo_term.map(norm),matched_term_source='EFO'),ind.assign(match_name=ind.mesh_heading.map(norm),matched_term_source='MeSH')],ignore_index=True)
    linked=aliases.merge(labels,on='match_name',how='inner').drop_duplicates(['drugind_id','disease_id'])
    linked['disease_id']=linked.disease_id.map(disease)
    linked=linked.merge(refs.groupby('drugind_id').agg(evidence_source=('ref_type',lambda x:';'.join(sorted(set(x.dropna().astype(str))))),reference_ids=('ref_id',lambda x:';'.join(sorted(set(x.dropna().astype(str))))),reference_urls=('ref_url',lambda x:';'.join(sorted(set(x.dropna().astype(str)))))).reset_index(),on='drugind_id',how='left')
    save(linked,'chembl36_indication_evidence_rows')
    for phase,label in [(3,'phase3plus'),(4,'phase4')]:
        ref=linked[linked.max_phase_for_ind.ge(phase)].groupby(['disease_id','drug_id'],as_index=False).agg(drug_name=('drug_name','first'),max_phase=('max_phase_for_ind','max'),drugind_ids=('drugind_id',lambda x:';'.join(map(str,sorted(set(x))))),evidence_source=('evidence_source',lambda x:';'.join(sorted(set(x.dropna().astype(str))))),reference_ids=('reference_ids',lambda x:';'.join(sorted(set(x.dropna().astype(str))))),reference_urls=('reference_urls',lambda x:';'.join(sorted(set(x.dropna().astype(str))))))
        ref['label']=1;save(ref,'reference_chembl36_'+label)

        expected=pd.read_csv(ROOT/'tables'/('Table_S2_reference_relationships.tsv' if phase==3 else 'Table_S2b_phase4_relationships.tsv'),sep='\t')
        assert set(zip(ref.disease_id,ref.drug_id))==set(zip(expected.disease_id,expected.drug_id))
        print(label,len(ref))
if __name__=='__main__':main()
