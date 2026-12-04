import csv
from pathlib import Path
from modules import get
from modules.base import RunContext
from modules.closure_audit import build

def test_audit_closed_documented(tmp_path):
    out=tmp_path/'out'; base=out/'regulatory_cycles'/'g'
    base.mkdir(parents=True)
    (base/'cycles.tsv').write_text('genome\tcycle_id\tcycle_type\ttf\tsign_product\tn_missing\n'
        'g\tc1\tfeedback_metabolic\tX\t+\t0\n')
    cols=['cycle_id','edge_type','claim_level','status','sign','source_ref']
    rows=[['c1','tf_operon','documented','documented','+','srcA'],
          ['c1','operon_gene','structural','structural','+','srcB'],
          ['c1','gene_reaction','curated_reference','curated_reference','+','srcC'],
          ['c1','reaction_metabolite','curated_reference','curated_reference','+','srcD'],
          ['c1','metabolite_tf','curated_reference','consensus','+','srcE']]
    with (base/'cycle_edges.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t'); w.writerow(cols); w.writerows(rows)
    r=build(out,'g'); assert r['rows'][0]['closure_status']=='closed_documented'

def test_audit_conflict_not_closed(tmp_path):
    out=tmp_path/'out'; base=out/'regulatory_cycles'/'g'; base.mkdir(parents=True)
    (base/'cycles.tsv').write_text('genome\tcycle_id\tcycle_type\ttf\tsign_product\tn_missing\n'
        'g\tc1\tfeedback_metabolic\tX\tunknown\t0\n')
    (base/'cycle_edges.tsv').write_text('cycle_id\tedge_type\tclaim_level\tstatus\tsign\tsource_ref\n'
        'c1\ttf_operon\tdocumented\tdocumented\t-\tsrc\n'
        'c1\toperon_gene\tstructural\tstructural\t+\tsrc\n'
        'c1\tgene_reaction\tcurated_reference\tcurated_reference\t+\tsrc\n'
        'c1\treaction_metabolite\tcurated_reference\tcurated_reference\t+\tsrc\n'
        'c1\tmetabolite_tf\tunknown\tconflict\tunknown\tsrc\n')
    r=build(out,'g'); assert r['rows'][0]['closure_status']=='not_closed'
