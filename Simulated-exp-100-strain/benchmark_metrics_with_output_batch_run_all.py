import re
import os
import numpy as np
from sklearn.metrics import confusion_matrix,accuracy_score, precision_score, recall_score, f1_score
from check_lab_wd import check
#exit()


#indir='res_snp1000_indel100'
#indir='res_snp100_indel50_re_new_snp_only_re'
sp=['ecoli','cae','kcp','cdi','sau','spn']
#sp=['cae','kcp','ecoli']
#sp=['ecoli']
#sp=['ecoli']
#depth=['10x','20x','30x','40x','50x']
#depth=['VP_strain100_new']
#depth=['0.5p','0.1p','0.05p']
depth=['1p','0.5p','0.1p','0.05p']
#depth=['10x','20x','30x']
#depth=['50x']
#mtp=[1,0]
def run_all(sp,depth,mtp):
	indir='VP_strain100_new/res_snp_indel_msprime_'+depth+'/'+sp
	#indir='res_snp100_indel50_ls_l150/ecoli'
	#indir='res_snp100_indel50_ls_l150/ecoli'
	#mtp=1
	odir='stat_metrics/'+depth
	if mtp==1:
		outfile='snp_100_indel50_'+sp+'_mix_ls_l150.csv'
	else:
		outfile='snp_100_indel50_'+sp+'_snp_only_ls_l150.csv'
	#pos_dir='/pool001/herui728/Datasets/Cae_2022/Get_all_data/pos_list'
	#pos_dir='pos_true_ecoli/group_snp1000_indel100'
	#pos_dir='pos_true_ecoli_mummer'
	pos_dir='pos_true_ls_l150_new_'+depth
	# Mix
	if mtp==1:
		lab='pos_true_ls_l150_new_'+depth+'/sim_reads_'+sp+'_mix_ls_l150.txt'
		wd_out='../../../WideVariant-DL/local_analysis/VP_strain100_msprime_'+depth+'/sim_reads_'+sp+'_mix_ls_l150/snv_table_cnn_plus_filter.txt'
	else:
		# SNP only
		lab='pos_true_ls_l150_new_1p/sim_reads_'+sp+'_snp_only_ls_l150.txt'
		wd_out='../../../WideVariant-DL/local_analysis/t1/'+depth+'_msprime_new_fix/sim_reads_'+sp+'_snp_only_ls_l150/snv_table_cnn_plus_filter.txt'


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
		tn, fp, fn, tp = confusion_matrix(y_true, y_pred,labels=[0,1]).ravel()

		# Calculate metrics
		accuracy = accuracy_score(y_true, y_pred)
		precision = precision_score(y_true, y_pred)
		recall = recall_score(y_true, y_pred)
		f1 = f1_score(y_true, y_pred)
		print(pre,'Acc:',accuracy,' Precision:',precision,' Recall:',recall,' F1:',f1)
		print('TN:',tn,' FP:',fp,' FN:',fn,' TP:',tp,'\n\n')
		return tn,fp,fn,tp,accuracy,precision,recall,f1

	def process_tools(indir,odir,pre,mix_y):
		y_pred=[]
		y_true=[]
		total_true=0
		for filename in os.listdir(indir):
			if re.search('matrix',filename):continue
			#if re.search('l75',filename):continue
			if mix_y==0:
				if re.search('mix',filename):continue
			else:
				if re.search('snp',filename):continue
			print('Process ',filename,' starts...')
			#print(filename)
			#exit()
			# Load lab
			pos_true=load_lab(pos_dir+'/'+filename+'.txt')
			total_true+=len(pos_true)
			#print(len(pos_true))
			#exit()
			if pre=='gatk':
				# GATK
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_gatk.tsv'):
					print(filename,' - GATK not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/'+filename+'_gatk.tsv','r')
			if pre=='samtools':
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_samtools.tsv'):
					print(filename,' - samtools not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/'+filename+'_samtools.tsv','r')
			if pre=='bactsnp':
				if not os.path.exists(indir+'/'+filename+'/snps_wo_ref.tsv'):
					print(filename,' - BactSNP not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/snps_wo_ref.tsv','r')
			if pre=='varscan':
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_varscan.tsv'):
					print(filename,' - varScan not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/'+filename+'_varscan.tsv','r')
			if pre=='snippy':
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_snippy.tab'):
					print(filename,' - snippy not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/'+filename+'_snippy.tab','r')
			if pre=='freebayes':
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_freebayes.tsv'):
					print(filename,' - freeBayes not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
				f=open(indir+'/'+filename+'/'+filename+'_freebayes.tsv','r')
			if pre=='breseq':
				if not os.path.exists(indir+'/'+filename+'/'+filename+'_combined_combined_snp.tsv'):
					print(filename,'- breseq not finished for this one! Exit!')
					return 0,0,0,0,0,0,0,0,0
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
			'''	
			for p in pos:
				if p not in pos_true and pre=='snippy':
					print(pre,'fp:',p)
			if pre=='snippy':
				exit()
			'''
			for p in pos_true:
				if p not in pos:
					print('fn:',p)
		    


			#exit()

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
		return tn,fp,fn,tp,accuracy,precision,recall,f1,total_true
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
	o2=open(odir+'/'+outfile,'w+')
	o2.write('Datasets:'+outfile+'\n')
	o2.write('Tools,Total_True_SNP,TP,FP,FN,Recall,Precision,F1-score,Accuracy\n')

	# Mix
	if mtp==1:
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/bactsnp',odir,'bactsnp',1)
		if not total_true==0:
			write_metrics('BactSNP',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		#exit()
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/gatk',odir,'gatk',1)
		if not total_true==0:
			write_metrics('GATK',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/samtools',odir,'samtools',1)
		if not total_true==0:
			write_metrics('Samtools',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/varscan',odir,'varscan',1)
		if not total_true==0:
			write_metrics('VarScan',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/snippy',odir,'snippy',1)
		if not total_true==0:
			write_metrics('Snippy',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1=check(lab,wd_out)
		#print('accusnv:',tp,fn)
		#if not tp==0 and not fn==0:
		write_metrics('AccuSNV',tp+fn,tp,fp,fn,recall,precision,f1,accuracy,o2)
		'''
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/breseq',odir,'breseq',1)
		if not total_true==0:
			write_metrics('Breseq',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/freebayes',odir,'freebayes',1)
		if not total_true==0:
			write_metrics('freeBayes',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		'''
	else:
		# SNP only
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/bactsnp',odir,'bactsnp',0)
		if not total_true==0:
			write_metrics('BactSNP',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		#exit()
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/gatk',odir,'gatk',0)
		if not total_true==0:
			write_metrics('GATK',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/samtools',odir,'samtools',0)
		if not total_true==0:
			write_metrics('Samtools',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		#exit()
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/varscan',odir,'varscan',0)
		if not total_true==0:
			write_metrics('VarScan',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/snippy',odir,'snippy',0)
		if not total_true==0:
			write_metrics('Snippy',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1=check(lab,wd_out)
		if not tp==0 and not fn==0:
			write_metrics('AccuSNV',tp+fn,tp,fp,fn,recall,precision,f1,accuracy,o2)
		#exit()
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/breseq',odir,'breseq',0)
		if not total_true==0:
			write_metrics('Breseq',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)
		tn,fp,fn,tp,accuracy,precision,recall,f1,total_true=process_tools(indir+'/freebayes',odir,'freebayes',0)
		if not total_true==0:
			write_metrics('freeBayes',total_true,tp,fp,fn,recall,precision,f1,accuracy,o2)

for d in depth:
	for s in sp:
		run_all(s,d,1)
		#run_all(s, d, 0)
		#exit()
