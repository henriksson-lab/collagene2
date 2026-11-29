#!/usr/bin/env python3
"""Maintainer-only exact pinned IMGT TCR factual curation; not an application runtime."""
from pathlib import Path
import json, hashlib, collections, argparse
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--source-directory',type=Path,required=True)
ap.add_argument('--crate-directory',type=Path,required=True)
args=ap.parse_args()
CAP=args.source_directory
ROOT=args.crate_directory

def pos(number, insertion=None):
    return {
        "number": number,
        "insertion": "None" if insertion is None else {"Letters": insertion},
    }


def require(ok,reason):
    if not ok: raise ValueError(reason)

PINS={'Homo_sapiens-TRAJ.fasta': 'b48e8adbcb5c73b4f52ac5879575e82d6924d15c6f2aeb81d99163b2f95b20db', 'Homo_sapiens-TRAV.fasta': '948eaea3ad9723a1fa841416b27e04f6742877e633c0ecbeab8dd0a8a57fd95e', 'Homo_sapiens-TRBJ.fasta': '7dd9f95f184952aca7fa50bf60770331f5d40ef68257d5caf51c4f5195c08edc', 'Homo_sapiens-TRBV.fasta': '2e5419c00898f403be31ad67d0c6ee17b3d9f259b49f57fee20efb78cc23a74a', 'Homo_sapiens-TRDJ.fasta': '528a60fff5902252c0502822fb84679e6be58577a04612e73f1ebb88a2198b05', 'Homo_sapiens-TRDV.fasta': 'c0bcded1d267bb7b30b171e953232e535702c36c7b0a2c66047fefea7c7156a8', 'Homo_sapiens-TRGJ.fasta': 'c5102996f27eecdbb3b706f048be3d3b34c0ff3c43713f795e9782bd8f37af5f', 'Homo_sapiens-TRGV.fasta': 'e20c8d117d2b0ec01a032cd98b51ac0f3768617b2737f7f5ddefa2d49a3c4adf', 'Mus_musculus-TRAJ.fasta': '039b58c75a693f5db2aa7fbfb4687400f27a7d66d5910b2dfe6e9db53809985a', 'Mus_musculus-TRAV.fasta': 'aa65e66c0e1fa764443ea7a8dd00033a8dd84b6e5c7e7d50d2288421da1b9324', 'Mus_musculus-TRBJ.fasta': 'ce2cbf1bca98fd6c44bdc1c1fef6f9b4017af6deabe3f02751020217f9cea1e5', 'Mus_musculus-TRBV.fasta': '593f742e79beff3d7db9bd80297a7c56a07a4291512dbf3bf73541db3c2c9c7d', 'Mus_musculus-TRDJ.fasta': '6276c6ea88f4f248fa5c37886a6194a5d6b1b47f1f0927828b4b497e8401ca34', 'Mus_musculus-TRDV.fasta': '41956333b48e440e2adeaf7b9546a2fe1f60ba7853b2027fb4e1b5067729c49c', 'Mus_musculus-TRGJ.fasta': 'f94fdc2e01408624ea68f6c805ebb0bb14e1fea7689bdf925c6a384289f68661', 'Mus_musculus-TRGV.fasta': '842160d7eb875dbd036faeb013d94e595a7bf429a153be54ee400681b7fd6b53'}

def ordered(d,id,edition,scientific,taxid,cohort):
 return {'version':5,'id':id,'edition':edition,'taxonomy':{'scientific_name':scientific,'taxonomy_id':'NCBITAXON:'+taxid},'cohort':cohort,'source_policy':d['source_policy'],'license':d['license'],'license_url':d['license_url'],'scope':d['scope'],'j_label_rule':d['j_label_rule'],'sources':d['sources'],'v_entries':d['v_entries'],'j_entries':d['j_entries']}
TABLE='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
def aa(c):return TABLE[sum('TCAG'.index(x)*p for x,p in zip(c,[16,4,1]))]
def translate(s):return ''.join(aa(s[i:i+3]) for i in range(0,len(s),3))
def records(raw):
 for b in raw.decode().split('>')[1:]:
  h,*ls=b.splitlines();yield h,''.join(ls).upper()
observations={}
for sp,taxid,title in [('Homo_sapiens','9606','human'),('Mus_musculus','10090','mouse')]:
 sources=[];vs=[];js=[];allraw=b'';obs=[]
 for locus in ['TRA','TRB','TRG','TRD']:
  for region in ['V','J']:
   group=locus+region;raw=(CAP/(sp+'-'+group+'.fasta')).read_bytes(); require(len(raw)<=262144 and hashlib.sha256(raw).hexdigest()==PINS[sp+'-'+group+'.fasta'], 'exact source bytes');allraw+=raw;rows=list(records(raw));source=len(sources)
   src={'set_id':f'IMGT:{sp}:{group}:202643-4','set_ref':f'IMGT/V-QUEST {sp} {group} release202643-4','release_version':2026434,'release_date':'2026-10-22','species':sp.replace('_',' '),'taxonomy_id':'NCBITAXON:'+taxid,'locus':locus,'author':'IMGT, Université de Montpellier and CNRS','url':f'https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/{sp}/TR/{group}.fasta','sha256':hashlib.sha256(raw).hexdigest(),'original_records':len(rows),'v_records':0,'j_records':0,'excluded':[]}
   for h,s in rows:
    f=h.split('|'); f=f[:-1] if f[-1]=='' else f;label=f[1];ref=f'IMGT:{sp}:{group}:{label}';why=None;record={'file':sp+'-'+group+'.fasta','header':h,'allele_ref':ref,'raw_characters':len(s),'functionality':f[3]}
    if len(f)!=15:why='Unsupported IMGT header field count; exact raw record retained.'
    elif f[13].strip() or f[14].strip():why='Partial or reverse-complement record not admitted to complete coding-grid source policy.'
    elif f[8].strip() or f[9].strip() or f[10].strip():why='Source additions/removals/corrections require separate pinned coordinate curation; raw header retained.'
    elif region=='V':
     labels=[]
     for n in range(1,105):
      labels.append(pos(n))
      if sp=='Mus_musculus' and locus in ['TRA','TRD'] and n in [8,84]:labels.append(pos(n,'A'))
     n=len(labels);dna=s[:n*3]
     if f[7]!='1':why='Non-1 V codon start requires source-specific aligned-label evidence.'
     elif len(dna)!=n*3:why='Reference does not supply the complete source-declared V grid through C104.'
     elif any(c not in 'ACGT.' for c in dna):why='Ambiguous V coding calls do not establish concrete reference residues.'
     else:
      codons=[dna[i:i+3] for i in range(0,len(dna),3)]
      if any('.' in c and c!='...' for c in codons):why='Split-gap source codon requires explicit nucleotide-to-label curation.'
      else:
       protein=''.join('-' if c=='...' else aa(c) for c in codons)
       if '*' in protein:why='A stop codon prevents a complete stop-free V-prefix reference model; raw functionality label retained.'
       else:
        residues=[p for p,a in zip(labels,protein) if a!='-'];cdrs=[]
        for kind,low,high in [(1,27,38),(2,56,65)]:
         indices=[i for i,p in enumerate(residues) if low<=p['number']<=high]
         if not indices:why='No occupied source CDR interval in the complete V-prefix grid.';break
         cdrs.append({'kind':kind,'start':indices[0],'end':indices[-1]+1})
        if why is None:
         at=lambda n:protein[next(i for i,p in enumerate(labels) if p==pos(n))]
         v={'source':source,'allele_ref':ref,'allele_id':f[0]+':'+label,'label':label,'release_version':2026434,'source_header':h,'aligned_nucleotides':dna,'aligned_protein':protein,'alignment_labels':labels,'cdrs':cdrs,'non_cysteine_anchors':[n for n in [23,104] if at(n)!='C']}
         vs.append(v);src['v_records']+=1;record['named_column_count']=n;record['anchor_codons']={str(x):dna[next(i for i,p in enumerate(labels) if p==pos(x))*3:next(i for i,p in enumerate(labels) if p==pos(x))*3+3] for x in [23,41,104]}
    else:
     if f[7] not in ['1','2','3']:why='J codon start is not concrete 1..3.'
     elif any(c not in 'ACGT' for c in s):why='Ambiguous or gapped J calls do not establish a concrete complete-codon tail.'
     else:
      frame=int(f[7])-1;end=frame+((len(s)-frame)//3)*3;protein=translate(s[frame:end]);anchors=[i for i in range(len(protein)-3) if protein[i]=='F' and protein[i+1]=='G' and protein[i+3]=='G']
      if len(anchors)!=1:why='A unique in-frame source J-PHE/FGxG reference anchor is not established.'
      else:
       offset=frame+anchors[0]*3;tail=protein[anchors[0]:]
       if '*' in tail or not 10<=len(tail)<=12:why='Source complete J-PHE tail lies outside admitted 10..12 stop-free codons; no truncation or synthetic extension.'
       else:
        j={'source':source,'allele_ref':ref,'allele_id':f[0]+':'+label,'label':label,'release_version':2026434,'source_header':h,'original_sequence':s,'coding_nucleotides':s,'gene_start':1,'gene_end':len(s),'provider_codon_frame':int(f[7]),'provider_j_cdr3_end':offset+1,'anchor_offset':offset,'fr4_nucleotides':s[offset:end],'fr4_protein':tail,'fr4_positions':[pos(i) for i in range(118,118+len(tail))],'trailing_nucleotides':s[end:]}
        js.append(j);src['j_records']+=1;record['anchor_offset']=offset;record['complete_tail']=tail;record['trailing_partial']=s[end:]
    if why:src['excluded'].append({'allele_ref':ref,'reason':why,'sequence_type':region})
    record['omission_reason']=why;obs.append(record)
   if len(src['excluded'])>128:raise ValueError('bounded exclusions exceeded')
   sources.append(src)
 d={'source_policy':{'PinnedColumns':{'gapped_sha256':hashlib.sha256(allraw).hexdigest(),'column_policy':'Provider IMGT-gapped V coding grid through 104; exact ordered named labels 1..104. Mouse TRA/TRD additionally retain 8A and 84A, following IMGT release 201145-2 (10 November 2011). Raw triplet ordinals never substitute for these labels. Source headers retain functionality, strain, genomic interval and corrections; no chain/activity inference.','j_phase_policy':'IMGT FASTA codon-start phase; unique in-frame J-PHE FGxG, actual complete codons 118 through at most 129; terminal partial bases stay unnumbered. This is conditional reference correspondence, not evidence of rearrangement, expression or function.'}},'license':'CC-BY-4.0','license_url':'https://creativecommons.org/licenses/by/4.0/','scope':f'{title} TRA/TRB/TRG/TRD source-scoped V-prefix and J-FR4 reference facts; no D/rearrangement/productivity classification','j_label_rule':'IMGT-118-source-complete-J-codons','sources':sources,'v_entries':vs,'j_entries':js}
 d=ordered(d,f'imgt-{title}-tcr-202643-4','202643-4',sp.replace('_',' '),taxid,'Provider human TCR reference sets' if title=='human' else 'Provider mixed mouse strain/hybrid reference sets; source headers retain actual strain, no C57BL/6J substitution')
 out=ROOT/'data'/f'imgt-{title}-tcr-202643-4';out.mkdir(exist_ok=True)
 data=json.dumps(d,separators=(',',':'),ensure_ascii=False)+'\n';(out/'references.json').write_text(data)
 observations[title]=obs
 print(title,'V',len(vs),'J',len(js),'omitted',sum(len(s['excluded']) for s in sources),'bytes',len(data.encode()),'FR4lengths',dict(collections.Counter(len(j['fr4_protein']) for j in js)))
(ROOT/'data/imgt-tcr-202643-4/record-observations.json').write_text(json.dumps(observations,indent=2)+'\n')
