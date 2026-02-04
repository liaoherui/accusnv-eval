import re
import os

def generate_script(sp,depth_file,root,out,o):
	f=open(depth_file,'r')
	depth=[]
	while True:
		line=f.readline().strip()
		if not line:break
		depth.append(int(line))

	snp=100
	snp2=50
	indel=50
	indel2=20
	pre='group_snp_indel_msprime'
	#sp='spn'

	reads_out_dir=out+'/'+root+'/sim_reads_'+sp+'_mix_ls_l150/'+pre
	reads_out_dir_new=out+'/'+root+'/sim_reads_'+sp+'_mix_ls_l150/'+pre
	reads_out_dir2=out+'/old_data_with_many_10x/sim_reads_'+sp+'_snp_only_ls_l150/'+pre
	reads_out_dir2_new=out+'/sim_reads_'+sp+'_snp_only_ls_l150_more_real/'+pre
	#pos_list='pos_true_cae'
	genome_num=100

		
	#out_file=out+'/sim_reads_'+sp+'_mix_ls_l150.sh'
	#out_file2=out+'/sim_reads_'+sp+'_snp_only_ls_l150.sh'
	data_list=out+'/data_dir/'+root+'/'
	curren_dir='/home/herui728/mit_lieberman/projects/herui/Benchmark_exp/Data/Strain100_Exp_new'

	if not os.path.exists(data_list):
		os.makedirs(data_list)
	#o=open(out_file,'w+')
	#o2=open(out_file2,'w+')
	o3=open(data_list+'/sim_reads_'+sp+'_mix_ls_l150.txt','w+')
	#o4=open(data_list+'/sim_reads_'+sp+'_snp_only_ls_l150.txt','w+')
	#o5=open(pos_list+'/cae_mix_true.txt','w')
	#o5=open(pos_list)

	#if not path.exists(data_list):
	#	os.makedirs(data_list)
	#if not os.path.exists(pos_list):
	#	os.makedirs(pos_list)
	c=0
	for j in range(genome_num):
		# j=1 -> strain1-10
		# j=2 -> strain11-20
		# j=3 -> strain21-30
		# .......
		if sp == 'cae':
			ref = 'ref_new_mut/c_acnes_'+root+'_mut.simseq.genome.fa'
		if sp == 'ecoli':
			ref = 'ref_new_mut/e_coli_'+root+'_mut.simseq.genome.fa'
		if sp == 'kcp':
			ref = 'ref_new_mut/klebsiella_'+root+'_mut.simseq.genome.fa'
		if sp == 'sau':
			ref = 'ref_new_mut/staphylococcus_'+root+'_mut.simseq.genome.fa'
		if sp == 'cdi':
			ref = 'ref_new_mut/c_difficile_'+root+'_mut.simseq.genome.fa'
		if sp == 'spn':
			ref = 'ref_new_mut/streptococcus_'+root+'_mut.simseq.genome.fa'
		snp='vcf/'+root+'/'+sp+'/snp/strain'+str(j+1)+'/snp.vcf'
		indel='vcf/'+root+'/'+sp+'/indel/strain'+str(j+1)+'/indel.vcf'
		#for i in range(genome_num):
		if True:
			#plus=j*10
			if not os.path.exists(reads_out_dir_new+'/strain'+str(j+1)):
				os.makedirs(reads_out_dir_new+'/strain'+str(j+1))
			'''
			if not os.path.exists(reads_out_dir2_new+'/strain'+str(j+1)):
				os.makedirs(reads_out_dir2_new+'/strain'+str(j+1))
			'''

			o.write('simuG -refseq '+ref+' -snp_vcf '+str(snp)+' -indel_vcf '+str(indel)+' -prefix '+reads_out_dir+'/strain'+str(j+1)+'/sim'+'\n')
			o.write('art_illumina -i '+reads_out_dir+'/strain'+str(j+1)+'/sim.simseq.genome.fa  -l 150 -f '+str(depth[c])+'  -ss HS25 -p -m 200 -s 10 -o '+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'_\n')
			o.write('rm '+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'*.aln\n')
			o.write('gzip '+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'_1.fq\n')
			o.write('gzip '+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'_2.fq\n\n')
			o3.write('strain'+str(j+1)+'\t'+curren_dir+'/'+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'_1.fq.gz\t'+curren_dir+'/'+reads_out_dir_new+'/strain'+str(j+1)+'/strain'+str(j+1)+'_2.fq.gz\n')

			
			c+=1
	#return out_file,out_file2
	#ofile.write('sh '+out_file+'\n')
	#ofile.write('sh '+out_file2+'\n\n')
				
	#exit()


o=open('sim_100_vp_ecoli_reads_more_real_msprime_more_root.sh','w+')
depth_file='strain_depth_100_more_real.txt'
roots=['1p','0.5p','0.1p','0.05p']
for r in roots:
    generate_script('ecoli',depth_file,r,'VP_strain100_new',o)
    generate_script('cae',depth_file,r,'VP_strain100_new',o)
    generate_script('kcp',depth_file,r,'VP_strain100_new',o)
    generate_script('cdi',depth_file,r,'VP_strain100_new',o)
    generate_script('spn',depth_file,r,'VP_strain100_new',o)
    generate_script('sau',depth_file,r,'VP_strain100_new',o)
