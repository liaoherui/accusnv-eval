import re
import os

def generate_script(sp,depth,out,o):
	snp=100
	snp2=50
	indel=50
	indel2=20
	pre='group_snp'+str(snp)+'_indel'+str(indel)+'_ls'
	#sp='spn'

	reads_out_dir=out+'/sim_reads_'+sp+'_mix_ls_l150/'+pre
	reads_out_dir_raw='sim_reads_'+sp+'_mix_ls_l150/'+pre
	reads_out_dir2=out+'/sim_reads_'+sp+'_snp_only_ls_l150/'+pre
	reads_out_dir2_raw='sim_reads_'+sp+'_snp_only_ls_l150/'+pre
	#pos_list='pos_true_cae'
	genome_num=10

	#ref='ref/c_acnes_snp5k_indel500_mut.fasta'
	#ref='ref/c_acnes_snp25k_indel500_mut.simseq.genome.fa'
	#ref='ref/e_coli_snp46k_indel500_mut.simseq.genome.fa'
	#ref='ref/klebsiella_snp56k_indel500_mut.simseq.genome.fa'
	#ref='ref/staphylococcus_snp28k_indel500_mut.simseq.genome.fa'
	#ref='ref/c_difficile_snp42k_indel500_mut.simseq.genome.fa'
	#ref='ref/streptococcus_snp20k_indel500_mut.simseq.genome.fa'
	out_file=out+'/sim_reads_'+sp+'_mix_ls_l150.sh'
	out_file2=out+'/sim_reads_'+sp+'_snp_only_ls_l150.sh'
	data_list=out+'/data_dir_all_'+str(depth)+'x/'
	curren_dir='/home/herui728/mit_lieberman/projects/herui/Benchmark_exp/Data/Simulated_data_herui_large_exp'

	if not os.path.exists(data_list):
		os.makedirs(data_list)
	#o=open(out_file,'w+')
	#o2=open(out_file2,'w+')
	o3=open(data_list+'/sim_reads_'+sp+'_mix_ls_l150.txt','w+')
	o4=open(data_list+'/sim_reads_'+sp+'_snp_only_ls_l150.txt','w+')
	#o5=open(pos_list+'/cae_mix_true.txt','w')
	#o5=open(pos_list)

	#if not path.exists(data_list):
	#	os.makedirs(data_list)
	#if not os.path.exists(pos_list):
	#	os.makedirs(pos_list)

	for i in range(genome_num):
		if not os.path.exists(reads_out_dir+'/strain'+str(i+1)):
			os.makedirs(reads_out_dir+'/strain'+str(i+1))
		if not os.path.exists(reads_out_dir2+'/strain'+str(i+1)):
			os.makedirs(reads_out_dir2+'/strain'+str(i+1))
		if i+1>4:
			snp=snp2
			indel=indel2
		'''
		if i+1>4:
			if i+1==5 or i+1==6:
				ref=reads_out_dir+'/strain1/sim.simseq.genome.fa'
			if i+1==7 or i+1==8:
				ref=reads_out_dir+'/strain2/sim.simseq.genome.fa'
			if i+1==9 or i+1==10:
				ref=reads_out_dir+'/strain3/sim.simseq.genome.fa'
		'''
		#o.write('simuG -refseq '+ref+' -snp_count '+str(snp)+' -indel_count '+str(indel)+' -prefix '+reads_out_dir+'/strain'+str(i+1)+'/sim'+'\n')
		o.write('art_illumina -i '+reads_out_dir_raw+'/strain'+str(i+1)+'/sim.simseq.genome.fa  -l 150 -f '+str(depth)+'  -ss HS25 -p -m 200 -s 10 -o '+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'_\n')
		o.write('rm '+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'*.aln\n')
		o.write('gzip '+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'_1.fq\n')
		o.write('gzip '+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'_2.fq\n\n')
		o3.write('strain'+str(i+1)+'\t'+curren_dir+'/'+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'_1.fq.gz\t'+curren_dir+'/'+reads_out_dir+'/strain'+str(i+1)+'/strain'+str(i+1)+'_2.fq.gz\n')
		'''
		if i+1>4:
			ref=re.sub(reads_out_dir,reads_out_dir2,ref)
		'''

		#o2.write('simuG -refseq '+ref+' -snp_count '+str(snp)+' -prefix '+reads_out_dir2+'/strain'+str(i+1)+'/sim'+'\n')
		o.write('art_illumina -i '+reads_out_dir2_raw+'/strain'+str(i+1)+'/sim.simseq.genome.fa -l 150 -f '+str(depth)+' -ss HS25 -p -m 200 -s 10 -o ' +reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'_\n')
		o.write('rm '+reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'*.aln\n')
		o.write('gzip '+reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'_1.fq\n')
		o.write('gzip '+reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'_2.fq\n\n')
		o4.write('strain'+str(i+1)+'\t'+curren_dir+'/'+reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'_1.fq.gz\t'+curren_dir+'/'+reads_out_dir2+'/strain'+str(i+1)+'/strain'+str(i+1)+'_2.fq.gz\n')
	#return out_file,out_file2
	#ofile.write('sh '+out_file+'\n')
	#ofile.write('sh '+out_file2+'\n\n')
				
	#exit()


o=open('sim_50x_all_reads.sh','w+')
generate_script('ecoli',50,'50x',o)
generate_script('cae',50,'50x',o)
generate_script('kcp',50,'50x',o)
generate_script('cdi',50,'50x',o)
generate_script('spn',50,'50x',o)
generate_script('sau',50,'50x',o)
