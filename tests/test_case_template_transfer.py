import csv
from pathlib import Path
from modules import get
from modules.base import RunContext

def test_case_transfer(tmp_path):
    data=tmp_path/'data'; docs=tmp_path/'docs'; out=tmp_path/'out'
    base=data/'regulation'/'g'; base.mkdir(parents=True); docs.mkdir()
    (base/'genes.tsv').write_text('gene_id\tgene_name\ng1\tx\n')
    (base/'operons.tsv').write_text('operon_id\tlabel\nop1\tlacZYA\n')
    (base/'operon_genes.tsv').write_text('operon_id\tgene_id\tgene_name\nop1\tg1\tx\n')
    (data/'tf_candidates'/'g').mkdir(parents=True)
    (data/'tf_candidates'/'g'/'tf_candidates.tsv').write_text('gene\ttf_candidate\thmm_dbd\nx\tyes\tHTH\n')
    (out/'metabolic_edges'/'g').mkdir(parents=True)
    (out/'metabolic_edges'/'g'/'reaction_metabolite.tsv').write_text('metabolite\nallolactose\n')
    (docs/'documented_regulatory_loops.tsv').write_text(
        'loop_id\tspecies\tgenome\ttf\ttarget_operon_genes\tsignal_effector\n'
        'c1\tx\tg\tx\tlacZYA (x)\tallolactose\n')
    m=get('case_template_transfer'); r=m.run(RunContext(data_root=data,out_root=out,config={}),'g')
    assert r.ok, r.error
    rows=list(csv.DictReader(open(out/'case_template_transfer'/'g'/'case_instances.tsv'),delimiter='\t'))
    assert rows and rows[0]['status']=='template_complete'
