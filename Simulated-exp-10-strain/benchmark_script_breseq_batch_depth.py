import re
import os

def build_dir(indir):
	if not os.path.exists(indir):
		os.makedirs(indir)
def load_ref(infile):
	f=open(infile,'r')
	d={}
	while True:
		line=f.readline().strip()
		if not line:break
		ele=line.split('\t') 
		d[ele[0]]=ele[1]
	return d
#sp='cae'
def get_scripts(target_dir):
	suf='_ls_l150_'+target_dir+'_ecoli'
	#dd='data_dir_'+sp+'/group'+suf
	dd=target_dir+'/data_dir_all_'+target_dir
	o=open('batch_all_tools_breseq_ls_l150_'+target_dir+'.sh','w+')
	rodir=target_dir+'/res_snp100_indel50_ls_l150_breseq'
	rodir2=target_dir+'/res_snp100_indel50_ls_l150'
	#build_dir(odir2)
	#ox1=open('all_bench_tools_snippy.sh','w+')
	#ox2=open('all_bench_tools_freebayes.sh','w+')
	#o=open('rename_all.sh','w+')
	o.write('#!/bin/bash\n\n')
	dr=load_ref('ref_list_ls_l150.txt')
	fb_cmd=''
	for filename in os.listdir(dd):
		#if not re.search('ecoli',filename):continue
		pre=re.split('\.',filename)[0]
		sp=re.split('_',filename)[2]
		odir=rodir+'/'+sp
		if not os.path.exists(odir):
			os.makedirs(odir)
		#o.write("LOGFILE=\"tem/"+pre+".txt\"\n\n")
		##### BactSNP
		#o.write('#### BactSNP ####\n')
		#o.write('##### '+pre+' #####\n')
		#o.write('echo \">>>>BactSNP/'+pre+'\" >> \"$LOGFILE\"\n')
		#o.write('/usr/bin/time -v bash -c \" bactsnp -q '+dd+'/'+filename+' -r ref/genome.fasta -o res/bactsnp/'+pre+'\" 2>> \"$LOGFILE\" \n\n')

		# Build tem files folder
		build_dir(odir+'/tem_files/'+pre)
		tmd=odir+'/tem_files/'+pre
		f=open(dd+'/'+filename,'r')
		ref=dr[pre]
		#if pre=='Lineage_3e':continue
		o.write('######### --- Start process Lineage:'+pre+' --- ##########\n\n')
		#o.write('gatk CreateSequenceDictionary -R '+ref+'\n')
		#o.write('bwa index '+ref+'\n\n')
		all_s=[]
		all_md_bam=[]
		all_gvcf=[]
		all_sm_bam=[]
		all_bq=[]
		build_dir(tmd+'/polish_data')
		while True:
			line=f.readline().strip()
			if not line:break
			ele=line.split('\t')
			#fq=re.split(',',ele[-1])
			#pod_1=ele[0]+'_1.fq.gz'
			#pod_2=ele[0]+'_2.fq.gz'
			o.write('##### --- Start process sample:'+ele[0]+' --- ######\n')
			#o.write('fastp -w 8  -i '+ele[1]+' -o '+tmd+'/polish_data/'+pod_1+'\n')
			#o.write('fastp -w 8  -i '+ele[1]+' -o '+tmd+'/polish_data/'+pod_2+'\n')
			o.write('breseq -j 16 --brief-html-output  -r '+ref +' -o '+tmd+'/'+ele[0]+'_breseq '+ele[1]+' '+ele[2]+'\n')
			#o.write('tar -czvf '+tmd+'/'+ele[0]+'_breseq/output/evidence.tar.gz '+tmd+'/'+ele[0]+'_breseq/output/evidence \n')
			o.write('./add_info_vcf.sh '+tmd+'/'+ele[0]+'_breseq/output/output.vcf\n')
			o.write('bcftools view -Oz -o '+tmd+'/'+ele[0]+'_breseq/output/output.vcf.gz '+tmd+'/'+ele[0]+'_breseq/output/output_with_format.vcf\n')
			o.write('bcftools index '+tmd+'/'+ele[0]+'_breseq/output/output.vcf.gz \n')
			all_bq.append(tmd+'/'+ele[0]+'_breseq/output/output.vcf.gz')
			#exit()
		#continue
		build_dir(odir+'/breseq/'+pre)
		o.write('bcftools merge -o '+odir+'/breseq/'+pre+'/'+pre+'_combined.vcf -O v '+' '.join(all_bq)+'\n')
		o.write('gatk SelectVariants --select-type-to-include SNP -R '+ref+' -V '+odir+'/breseq/'+pre+'/'+pre+'_combined.vcf -O '+odir+'/breseq/'+pre+'/'+pre+'_combined_combined_snp.vcf\n')
		odir2=rodir2+'/'+sp
		build_dir(odir2)
		if not os.path.exists(odir2+'/breseq/'+pre):
			os.makedirs(odir2+'/breseq/'+pre)
		o.write('gatk VariantsToTable -V '+odir+'/breseq/'+pre+'/'+pre+'_combined_combined_snp.vcf -F CHROM -F POS -F ID -F REF -F ALT -F QUAL -GF GT -O '+odir2+'/breseq/'+pre+'/'+pre+'_combined_combined_snp.tsv\n\n')
		#o.write('bcftools view -v snps -o res/breseq/'+pre+'/'+pre+'_combined_snps.vcf -O v res/breseq/'+pre+'/'+pre+'_combined.vcf\n\n')


get_scripts('10x')
get_scripts('20x')
get_scripts('30x')
get_scripts('40x')
get_scripts('50x')
