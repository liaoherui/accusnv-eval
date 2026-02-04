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
#dd='data_dir_cae/group_snp100_indel50_re'
#sp='cae'
def get_scripts(target_dir):

	suf=target_dir # raw 100 strain exp - main ariticle # '_ls_l150_'+target_dir+'_mr_0.05p'
	o=open('batch_all_tools_pass_test_'+suf+'.sh','w+')
	ox0=open('batch_all_tools_bactsnp_'+suf+'.sh','w+')
	ox1=open('batch_all_tools_snippy_'+suf+'.sh','w+')
	ox2=open('batch_all_tools_freebayes_'+suf+'.sh','w+')
	#o=open('rename_all.sh','w+')
	o.write('#!/bin/bash\n\n')
	dr=load_ref('ref_list_ls_l150.txt')
	fb_cmd=''
	roots=['1p','0.5p','0.1p','0.05p'] # '1p','0.5p','0.1p','0.05p'
	for root in roots:
		dd = target_dir + '/data_dir/'+root
		rodir=target_dir+'/res_snp_indel_msprime_'+root
		for filename in os.listdir(dd):
			#if target_dir=='10x' and re.search('ecoli',filename):continue
			#if not re.search('kcp',filename) and not re.search('cdi',filename):continue
			#if not re.search('ecoli',filename):continue
			pre=re.split('\.',filename)[0]
			sp=re.split('_',pre)[2]
			odir=rodir+'/'+sp
			#o.write("LOGFILE=\"tem/"+pre+".txt\"\n\n")
			##### BactSNP
			ox0.write('#### BactSNP ####\n')
			ox0.write('##### '+pre+' #####\n')
			ref=dr[pre]
			#o.write('echo \">>>>BactSNP/'+pre+'\" >> \"$LOGFILE\"\n')
			#o.write('/usr/bin/time -v bash -c \" bactsnp -q '+dd+'/'+filename+' -r ref/genome.fasta -o res/bactsnp/'+pre+'\" 2>> \"$LOGFILE\" \n\n')
			ox0.write('bactsnp -q '+dd+'/'+filename+' -r '+ref+' -o '+odir+'/bactsnp/'+pre+'\n\n')

			# Build tem files folder
			build_dir(odir+'/tem_files/'+pre)
			tmd=odir+'/tem_files/'+pre
			f=open(dd+'/'+filename,'r')
			ref=dr[pre]
			o.write('######### --- Start process Lineage:'+pre+' --- ##########\n\n')
			o.write('gatk CreateSequenceDictionary -R '+ref+'\n')
			o.write('bwa index '+ref+'\n')
			o.write('samtools faidx '+ref+'\n\n')
			all_s=[]
			all_md_bam=[]
			all_gvcf=[]
			all_sm_bam=[]
			while True:
				line=f.readline().strip()
				if not line:break
				ele=line.split('\t')
				#fq=re.split(',',ele[-1])
				o.write('##### --- Start process sample:'+ele[0]+' --- ######\n')
				o.write('#### Align ####\n\n')
				o.write('bwa mem -t 48 -R \'@RG\\tID:'+ele[0]+'\\tSM:'+ele[0]+'\' '+ref+' '+ele[1]+' '+ele[2]+' | samtools view -S -b - > '+tmd+'/'+ele[0]+'.bam \n\n' )
				o.write('samtools sort -@ 48 -O bam -o '+tmd+'/'+ele[0]+'.sorted.bam '+tmd+'/'+ele[0]+'.bam\n\n')
				o.write('gatk MarkDuplicates -I '+tmd+'/'+ele[0]+'.sorted.bam -O '+tmd+'/'+ele[0]+'.markdup.bam -M '+tmd+'/'+ele[0]+'.markdup.log --ASSUME_SORT_ORDER coordinate\n\n')
				o.write('samtools index '+tmd+'/'+ele[0]+'.markdup.bam\n\n')
				o.write('#### GATK ####\n\n')
				o.write('gatk HaplotypeCaller --plidy 1 -R '+ref+' --emit-ref-confidence GVCF -I '+tmd+'/'+ele[0]+'.markdup.bam -O '+tmd+'/'+ele[0]+'_gatk.gvcf\n\n')
				o.write('#### SAMtools ####\n\n')
				o.write('samtools view -h '+tmd+'/'+ele[0]+'.markdup.bam | awk \'$1 ~/^@/ || ($1 !~ /^@/ && $5>=30)\'|samtools view -b > '+tmd+'/'+ele[0]+'_sm.filt.bam\n\n')
				all_md_bam.append(tmd+'/'+ele[0]+'.markdup.bam')
				all_gvcf.append(tmd+'/'+ele[0]+'_gatk.gvcf')
				all_sm_bam.append(tmd+'/'+ele[0]+'_sm.filt.bam')
				all_s.append(ele[0])
				#exit()
			#continue
			build_dir(odir+'/gatk/'+pre)
			o.write('#### GATK_continue ####\n\n')
			o.write('gatk CombineGVCFs -R '+ref+' ')
			for s in all_gvcf:
				o.write('--variant '+s+' ')
			o.write(' -O '+tmd+'/'+pre+'_gatk_merged.vcf\n\n')
			o.write('gatk --java-options \"-Xmx4g\" GenotypeGVCFs -R '+ref+' -V '+tmd+'/'+pre+'_gatk_merged.vcf -O '+tmd+'/'+pre+'_gatk_merged.gvcf\n\n')
			o.write('gatk VariantFiltration --filter-expression \"QD < 2.0 || MQ < 40.0 || FS > 60.0 || SOR > 4.0 || MQRankSum < -12.5 ||ReadPosRankSum < -8.0\" --filter-name \"SNP_FILTER\" -R '+ref+' -V '+tmd+'/'+pre+'_gatk_merged.gvcf -O '+tmd+'/'+pre+'_gatk_filt.vcf\n\n')
			o.write('gatk SelectVariants --select-type-to-include SNP -R '+ref+' -V '+tmd+'/'+pre+'_gatk_filt.vcf -O '+odir+'/gatk/'+pre+'/'+pre+'_gatk_final.vcf\n\n')
			o.write('gatk VariantsToTable -V '+odir+'/gatk/'+pre+'/'+pre+'_gatk_final.vcf -F CHROM -F POS -F ID -F REF -F ALT -F QUAL -GF GT -O '+odir+'/gatk/'+pre+'/'+pre+'_gatk.tsv\n\n')
			build_dir(odir+'/samtools/'+pre)
			o.write('#### Samtools_continue  ####\n\n')
			o2=open(tmd+'/'+pre+'_sm_bam.list','w+')
			for s in all_sm_bam:
				o2.write(s+'\n')
			o2.close()
			o.write('bcftools mpileup  -O u -f '+ref+' -b '+tmd+'/'+pre+'_sm_bam.list| bcftools call --ploidy 1  -mv -O v -o '+tmd+'/'+pre+'_sm.vcf\n\n')
			o.write('gatk SelectVariants -V '+tmd+'/'+pre+'_sm.vcf --select-type-to-include SNP -O '+odir+'/samtools/'+pre+'/'+pre+'_sm_snp.vcf\n\n')
			o.write('gatk VariantsToTable -V '+odir+'/samtools/'+pre+'/'+pre+'_sm_snp.vcf -F CHROM -F POS -F ID -F REF -F ALT -F QUAL -GF GT -O '+odir+'/samtools/'+pre+'/'+pre+'_samtools.tsv\n\n')
			build_dir(odir+'/freebayes/'+pre)
			#o.write('#### FreeBayes ####\n\n')
			fb_cmd+='#### FreeBayes ####\n\n'
			o3=open(tmd+'/'+pre+'_md_bam.list','w+')
			for s in all_md_bam:
				o3.write(s+'\n')
			o3.close()
			#o.write('freebayes --ploidy 1 --report-monomorphic -f '+ref+' -L '+tmd+'/'+pre+'_md_bam.list'+' > '+tmd+'/'+pre+'_fb.vcf\n\n')
			fb_cmd+='freebayes --ploidy 1 --report-monomorphic -f '+ref+' -L '+tmd+'/'+pre+'_md_bam.list'+' > '+tmd+'/'+pre+'_fb.vcf\n\n'
			#o.write('vcffilter -f \"QUAL > 20 & TYPE = snp\" '+tmd+'/'+pre+'_fb.vcf > res/freebayes/'+pre+'/'+pre+'_fb_filt.vcf\n\n')
			fb_cmd+='vcffilter -f \"QUAL > 20 & TYPE = snp\" '+tmd+'/'+pre+'_fb.vcf > '+odir+'/freebayes/'+pre+'/'+pre+'_fb_filt.vcf\n\n'
			#o.write('get_snp_freebayes res/freebayes/'+pre+'/'+pre+'_fb_filt.vcf > '+pre+'/'+pre+'_freebayes.tsv\n\n')
			fb_cmd+='get_snp_freebayes '+odir+'/freebayes/'+pre+'/'+pre+'_fb_filt.vcf > '+odir+'/freebayes/'+pre+'/'+pre+'_freebayes.tsv\n\n'

			build_dir(odir+'/varscan/'+pre)
			o.write('#### Varscan ####\n\n')
			o.write('samtools mpileup -f '+ref+' -b '+tmd+'/'+pre+'_md_bam.list -o '+tmd+'/'+pre+'_varscan.mpileup\n\n')
			o4=open(tmd+'/'+pre+'_sample_varscan.list','w+')
			for s in all_s:
				o4.write(s+'\n')
			o4.close()
			o.write('varscan mpileup2cns '+tmd+'/'+pre+'_varscan.mpileup -vcf-sample-list '+tmd+'/'+pre+'_sample_varscan.list > '+odir+'/varscan/'+pre+'/'+pre+'_varscan.out\n\n')
			o.write('get_snp_varscan '+odir+'/varscan/'+pre+'/'+pre+'_varscan.out '+tmd+'/'+pre+'_sample_varscan.list > '+odir+'/varscan/'+pre+'/'+pre+'_varscan.tsv\n\n')
			build_dir(odir+'/snippy/'+pre)
			ox1.write('#### Snippy ####\n\n')
			os.system('snippy-multi '+dd+'/'+filename+' --ref '+ref+' --minfrac 0.9 > '+tmd+'/'+pre+'_snippy.sh')
			ox1.write('sh '+tmd+'/'+pre+'_snippy.sh\n\n')
			for s in all_s:
				o.write('rm -rf '+s+'\n')
				ox1.write('rm -rf '+s+'\n')
			ox1.write('\n')
			ox1.write('cp core.tab '+odir+'/snippy/'+pre+'/'+pre+'_snippy.tab\nrm core.tab\n')
			ox1.write('#get_snp_snippy <(cut --complement -f 3 core.tab)> '+odir+'/snippy/'+pre+'/'+pre+'_snippy.tsv\n\n')
			#exit()
		ox2.write(fb_cmd)

get_scripts('VP_strain100_new')

