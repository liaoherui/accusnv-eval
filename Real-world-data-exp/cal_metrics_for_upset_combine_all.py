import re
import os
import numpy as np
from sklearn.metrics import confusion_matrix,accuracy_score, precision_score, recall_score, f1_score
from check_lab_wd_check_fn import check
#exit()


#indir='res_snp1000_indel100'
#indir='res_snp100_indel50_re_new_snp_only_re'
#indir='res_kcp'
#indir='res_sau_pnas/'
#indir='res_sau_elife/'
indir='res_cdi_plos/'
odir='stat_metrics/'
#outfile='snp_5p_indel50_ecoli_mix_l150.csv'
#outfile='snp_5p_indel50_kcp_snp_only_l150.csv'
#outfile='snp_5p_indel50_ecoli_snp_only_l150.csv'
#pos_dir='/pool001/herui728/Datasets/Cae_2022/Get_all_data/pos_list'
#pos_dir='pos_true_cae/group_snp1000_indel100'
#pos_dir='pos_true_cae_mummer'
pos_dir='pos_list'
# Mix
#lab='pos_true/sim_reads_cae_mix_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_cae_mix/cnn_res.txt'
#lab='pos_true_ls_l150/sim_reads_ecoli_mix_ls_l150.txt'
#lab='pos_list/pos_kcp_science.txt'
#lab='pos_list/pos_sau_pnas.txt'
#lab='pos_list/pos_sau_elife.txt'
lab='pos_list/pos_cdi_plos.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_ls_l150/sim_reads_ecoli_mix/cnn_res.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_real_data/kcp_science/cnn_res.txt'
wd_out1='../../../WideVariant-DL/local_analysis/res_real_data_tem_test/kcp_science/snv_table_cnn_plus_filter.txt'
wd_out2='../../../WideVariant-DL/local_analysis/res_real_data_tem_test/sau_pnas/snv_table_cnn_plus_filter.txt'
wd_out3='../../../WideVariant-DL/local_analysis/res_real_data_tem_test/sau_elife/snv_table_cnn_plus_filter.txt'
wd_out4='../../../WideVariant-DL/local_analysis/res_real_data_tem_test/cdi_plos/snv_table_cnn_plus_filter.txt'

inarr=[['res_cdi_plos/','pos_list/pos_cdi_plos.txt',wd_out4,'cdi_plos'],['res_kcp/','pos_list/pos_kcp_science.txt',wd_out1,'kcp_science'],['res_sau_pnas/','pos_list/pos_sau_pnas.txt',wd_out2,'sau_pnas'],['res_sau_elife/','pos_list/pos_sau_elife.txt',wd_out3,'sau_elife']]
#lab='pos_true/sim_reads_sau_mix_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_sau_mix/cnn_res.txt'
#lab='pos_true/sim_reads_spn_mix_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_spn_mix/cnn_res.txt'
#lab='pos_true/sim_reads_cdi_mix_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_cdi_mix/cnn_res.txt'
# SNP only
#lab='pos_true/sim_reads_cae_snp_only_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_cae_snp_only/cnn_res.txt'
#lab='pos_true/sim_reads_ecoli_snp_only_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_ecoli_snp_only/cnn_res.txt'
#lab='pos_true/sim_reads_sau_snp_only_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_sau_snp_only/cnn_res.txt'
#lab='pos_true/sim_reads_spn_snp_only_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_spn_snp_only/cnn_res.txt'
#lab='pos_true/sim_reads_cdi_snp_only_l150.txt'
#wd_out='../../../WideVariant-DL/local_analysis/res_all_l150/sim_reads_cdi_snp_only/cnn_res.txt'

def load_lab(infile):
	f=open(infile,'r')
	pos=[]
	while True:
		line=f.readline().strip()
		if not line:break
		pos.append(int(line))
	return pos
	
def cal_metrics(pre,y_true,y_pred):
	# Calculate confusion matrix
	tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()

	# Calculate metrics
	accuracy = accuracy_score(y_true, y_pred)
	precision = precision_score(y_true, y_pred)
	recall = recall_score(y_true, y_pred)
	f1 = f1_score(y_true, y_pred)
	print(pre,'Acc:',accuracy,' Precision:',precision,' Recall:',recall,' F1:',f1)
	print('TN:',tn,' FP:',fp,' FN:',fn,' TP:',tp,'\n\n')
	return tn,fp,fn,tp,accuracy,precision,recall,f1	

def process_tools(indir,odir,pre,mix_y,lab_file):
	y_pred=[]
	y_true=[]
	total_true=0
	for filename in os.listdir(indir):
		'''
		if re.search('matrix',filename):continue
		#if re.search('l75',filename):continue
		if mix_y==0:
			if re.search('mix',filename):continue
		else:
			if re.search('snp',filename):continue
		'''
		#if not re.search('kcp',filename):continue
		print('Process ',filename,' starts...')
		#print(filename)
		#exit()
		# Load lab
		pos_true=load_lab(lab_file)
		total_true+=len(pos_true)
		#print(len(pos_true))
		#exit()
		if pre=='gatk':
			# GATK 
			f=open(indir+'/'+filename+'/'+filename+'_gatk.tsv','r')
		if pre=='samtools':
			f=open(indir+'/'+filename+'/'+filename+'_samtools.tsv','r')
		if pre=='bactsnp':
			f=open(indir+'/'+filename+'/snps_wo_ref.tsv','r')
		if pre=='varscan':
			f=open(indir+'/'+filename+'/'+filename+'_varscan.tsv','r')
		if pre=='snippy':
			f=open(indir+'/'+filename+'/'+filename+'_snippy.tab','r')	
		if pre=='freebayes':
			 f=open(indir+'/'+filename+'/'+filename+'_freebayes.tsv','r')
		if pre=='breseq':
			f=open(indir+'/'+filename+'/'+filename+'_combined_combined_snp.tsv','r')
		line=f.readline()
		#d={}
		pos=[]
		while True:
			line=f.readline().strip()
			if not line:break
			ele=line.split('\t')
			d={}
			if pre=='gatk' or pre=='samtools':
				for e in ele[6:]:
					e=re.sub('\|','/',e)
					#print(e)
					s=re.split('/',e)
					'''
					if len(s)==1:
						s=re.split('|',e)
					'''
					#print(s)
					#exit()
					if not s[0]==s[1]:continue
					if s[0]=='.' and s[1]=='.':continue
					d[e]=''
				if len(d)>1:
					pos.append(int(ele[1]))
					#print(ele[1],d)
			if pre=='bactsnp' or pre=='varscan' or pre=='freebayes':
				pos.append(int(ele[1]))
			if pre=='snippy':
				for e in ele[3:]:
					d[e]=''
				if len(d)>1:
					pos.append(int(ele[1]))
			if pre=='breseq':
				#print(ele)
				#exit()
				for e in ele[6:]:
					d[e]=''
				
				if len(d)>1:
					pos.append(int(ele[1]))	
		#print(len(pos))
		#exit()
		fp_p=[]
		for p in pos:
			'''
			if p not in pos_true:
				print('fp:',p)
			'''
			#if p not in pos_true:
			fp_p.append(p)	
		#exit()
		'''	
		for p in pos_true:
			if p not in pos:
				print('fn:',p)
	
		exit()
		'''
		comb_pos=np.union1d(np.array(pos),np.array(pos_true))			
		#print(len(comb_pos))
		#exit()
		pos_true_set = set(pos_true)
		pos_set = set(pos)
		y_true += [1 if p in pos_true_set else 0 for p in comb_pos]
		y_pred += [1 if p in pos_set else 0 for p in comb_pos]
		#print(y_true)
		#if filename=='Lineage_11a':break
	print('Total true SNPs:',total_true)
	tn,fp,fn,tp,accuracy,precision,recall,f1=cal_metrics(pre,y_true,y_pred)
	return fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true
	'''
	if not os.path.exists(odir):
		os.makedirs(odir)
	o=open(odir+'/'+pre+'_stat.txt','w+')
	c=0
	for s in y_true:
		o.write(str(s)+'\t'+str(y_pred[c])+'\n')
		c+=1
	'''

def write_metrics(tool,total_true,tp,fp,fn,recall,precision,f1,accuracy,o):
	o.write(tool+','+str(total_true)+','+str(tp)+','+str(fp)+','+str(fn)+','+str(recall)+','+str(precision)+','+str(f1)+','+str(accuracy)+'\n')
	
if not os.path.exists(odir):
	os.makedirs(odir)
#o2=open(odir+'/'+outfile,'w+')
#o2.write('Datasets:'+outfile+'\n')
#o2.write('Tools,Total_True_SNP,TP,FP,FN,Recall,Precision,F1-score,Accuracy\n')

def load_cp(fp_p,d,dname,pre):
	for p in fp_p:
		if p not in d:
			d[p]=1
		else:
			d[p]+=1
	for p in fp_p:
		if p not in dname:
			dname[p]=[pre]
		else:
			dname[p].append(pre)

# Mix
#tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/bactsnp',odir,'bactsnp',1)
#write_metrics('BactSNP',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
#exit()
def scan_truth(lab_file):
	f=open(lab_file,'r')
	truth=[]
	while True:
		line=f.readline().strip()
		if not line:break
		if line not in truth:
			truth.append(int(line))
	return truth

def extract_for_upset(indir,o,o2,lab_file,wd_out,dpre):
	ds={}
	dname={}
	truth=scan_truth(lab_file)
	load_cp(truth, ds, dname, 'truth')

	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/bactsnp',odir,'bactsnp',1,lab_file)
	#print(len(fp_p))
	#exit()
	load_cp(fp_p,ds,dname,'bactsnp')
	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/gatk',odir,'gatk',1,lab_file)
	#print(correct_p[:10],len(correct_p))
	#exit()
	#print(len(np.unique(fp_p)))
	#exit()
	#tem_fp_gatk=fp_p
	load_cp(fp_p,ds,dname,'gatk')
	#write_metrics('GATK',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/samtools',odir,'samtools',1,lab_file)
	load_cp(fp_p,ds,dname,'samtools')
	#write_metrics('Samtools',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/varscan',odir,'varscan',1,lab_file)
	load_cp(fp_p,ds,dname,'varscan')
	#write_metrics('VarScan',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/snippy',odir,'snippy',1,lab_file)
	load_cp(fp_p,ds,dname,'snippy')
	#write_metrics('Snippy',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
	fp_p,tn,fp,fn,tp,accuracy,precision,recall,f1=check(lab,wd_out)
	load_cp(fp_p,ds,dname,'accusnv')
	#o=open('kcp_science_fp_4tools_overlap.txt','w+')
	#o=open('cdi_plos_fp_6tools_overlap.txt','w+')
	#o2=open('kcp_science_fp_4tools_for_upset.tsv','w+')
	#o2=open('cdi_plos_fp_6tools_for_upset.tsv','w+')
	#o2.write('GATK\tSamtools\tVarScan\n')
	b=[]
	g=[]
	s=[]
	v=[]
	n=[]
	a=[]
	t=[]

	#d={}
	#for p in tem_fp_gatk:
	#	d[p]=''
	#print(len(d))
	#exit()
	for p in ds:
		if True:
			#print(p,ds[p],dname[p])
			o.write(dpre+'_'+str(p)+'\t'+str(ds[p])+'\t'+str(dname[p])+'\n')
			res=[]
			if 'truth' in dname[p]:
				t.append(dpre+'_'+str(p))
			if 'bactsnp' in dname[p]:
				b.append(dpre+'_'+str(p))
			if 'gatk' in dname[p]:
				g.append(dpre+'_'+str(p))
			if 'samtools' in dname[p]:
				s.append(dpre+'_'+str(p))
			if 'varscan' in dname[p]:
				v.append(dpre+'_'+str(p))
			if 'snippy' in dname[p]:
				n.append(dpre+'_'+str(p))
			if 'accusnv' in dname[p]:
				a.append(dpre+'_'+str(p))

	mid=max(len(g),len(s),len(v),len(a),len(b),len(n),len(t))
	#o2.write('Truth\BactSNP\tGATK\tSamtools\tVarScan\tSnippy\tAccuSNV\n')
	for c in range(mid):
		if len(t)>=c+1:
			o2.write(t[c] + '\t')
		else:
			o2.write(' \t')
		if len(b)>=c+1:
			o2.write(b[c]+'\t')
		else:
			o2.write(' \t')
		if len(g)>=c+1:
			o2.write(g[c]+'\t')
		else:
			o2.write(' \t')
		if len(s)>=c+1:
			o2.write(s[c]+'\t')
		else:
			o2.write(' \t')
		if len(v)>=c+1:
			o2.write(v[c]+'\t')
		else:
			o2.write(' \t')
		if len(n)>=c+1:
			o2.write(n[c]+'\t')
		else:
			o2.write(' \t')
		if len(a)>=c+1:
			o2.write(a[c]+'\n')
		else:
			o2.write(' \n')


	'''
	o2.write('GATK\t'+'\t'.join(g)+'\n')
	o2.write('Samtools\t'+'\t'.join(s)+'\n')
	o2.write('VarScan\t'+'\t'.join(v)+'\n')
	o2.write('AccuSNV\t'+'\t'.join(a)+'\n')
	'''

	#o2.close()

o=open('all_four_datasets_6tools_overlap.txt','w+')
o2=open('all_four_datasets_6tools_for_upset.tsv','w+')
o2.write('Truth\tBactSNP\tGATK\tSamtools\tVarScan\tSnippy\tAccuSNV\n')
for s in inarr:
	indir=s[0]
	lab_file=s[1]
	wd_out=s[2]
	dpre=s[3]

	extract_for_upset(indir, o, o2, lab_file, wd_out,dpre)
#transpose_tsv('kcp_science_fp_4tools_for_upset.tsv', 'kcp_science_output.tsv')	
#write_metrics('WideVariant-DL',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
exit()
#tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/breseq',odir,'breseq',1)
#write_metrics('Breseq',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
#tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/freebayes',odir,'freebayes',1)
#write_metrics('freeBayes',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
'''
# SNP only
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/bactsnp',odir,'bactsnp',0)
write_metrics('BactSNP',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
#exit()
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/gatk',odir,'gatk',0)
write_metrics('GATK',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/samtools',odir,'samtools',0)
write_metrics('Samtools',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/varscan',odir,'varscan',0)
write_metrics('VarScan',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/snippy',odir,'snippy',0)
write_metrics('Snippy',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
tn,fp,fn,tp,accuracy,precision,recall,f1=check(lab,wd_out)
write_metrics('WideVariant-DL',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
#exit()
tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/breseq',odir,'breseq',0)
write_metrics('Breseq',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
#tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/freebayes',odir,'freebayes',0)
#write_metrics('freeBayes',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
'''
