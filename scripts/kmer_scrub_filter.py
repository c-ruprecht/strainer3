#!/usr/bin/python 

import argparse
import sys
import gzip
import re
import io
import subprocess
import os
import pandas as pd

def open_counts(path):
    """Open a kmer_scrub_count(_individual) table as text.
    Handles .zst (global_counts.tsv.zst), .gz, and plain text."""
    if path.endswith('.zst'):
        try:
            import zstandard
            fh = open(path, 'rb')
            return io.TextIOWrapper(zstandard.ZstdDecompressor().stream_reader(fh), encoding='utf-8')
        except ImportError:
            proc = subprocess.Popen(['zstd', '-dc', path], stdout=subprocess.PIPE, text=True)
            return proc.stdout
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path)


def scrub_max_kmers(min_frac_to_keep, kmer_hash, total_kmers):
    min_kmer_count = -1
    fraction_kept = -1.0
    kmers_to_scrub = {} 
    total_kmers = float(total_kmers)

   # should add a quick version that first checks if the keys are fewer than threshold in which case it is waste of time to do the while loop
   # you would just return the keys

    # here we keep making our threshold more stringent until the number of kmers left drops below the threshold
    while(fraction_kept < min_frac_to_keep): 
        min_kmer_count+=1
        kmer_hits = 0

        for key,val in kmer_hash.items():
#            print(key + " " + str(val))
            if (val > min_kmer_count): 
                kmer_hits += 1

        fraction_kept = 1-(kmer_hits/total_kmers)
        sys.stderr.write("kept " + str(fraction_kept) + " with threshold " + str(min_kmer_count) + "\n")


    for key,val in kmer_hash.items():
        if (val > min_kmer_count): 
            kmers_to_scrub[key]=val

    sys.stderr.write("threshold was " + str(min_kmer_count) + " left with " + str(len(kmers_to_scrub)) + " out of " + str(total_kmers) + " that will be scrubbed\n")
    return kmers_to_scrub



def drug_scrub(drug_genome_hash, strain_hash, all_kmers):
    strain_hash_scrubbed = strain_hash
    for key in drug_genome_hash:
        if key in strain_hash_scrubbed:
            del strain_hash_scrubbed[key]

    return strain_hash_scrubbed



def independent_scrub(min_fraction, pangenome_hash, metagenome_hash, strain_hash, all_kmers):
    strain_hash_scrubbed = strain_hash
    kmers_to_scrub_pan = scrub_max_kmers(min_fraction, pangenome_hash, all_kmers)
    kmers_to_scrub_meta = scrub_max_kmers(min_fraction, metagenome_hash, all_kmers)

    for key in kmers_to_scrub_pan:
        if key in strain_hash_scrubbed:
            del strain_hash_scrubbed[key]
    for key in kmers_to_scrub_meta:
        if key in strain_hash_scrubbed:
            del strain_hash_scrubbed[key]
    
    return strain_hash_scrubbed


def joint_scrub(min_fraction, pangenome_hash, metagenome_hash, strain_hash, all_kmers, num_drug_scrubbed): 

    # convert from counts to percentages
    metagenome_sum = 0
    for key in metagenome_hash:
        metagenome_sum += metagenome_hash[key]

    for key in metagenome_hash:
#        print("mN" + str(metagenome_hash[key]))
        metagenome_hash[key]/=float(metagenome_sum)
#        print("mP" + str(metagenome_hash[key]))
#    print("meta " + str(metagenome_sum))

    pangenome_sum = 0
    for key in pangenome_hash:
        pangenome_sum += pangenome_hash[key]

    for key in pangenome_hash:
#        print("pN " + str(pangenome_hash[key]))
        pangenome_hash[key]/=float(pangenome_sum)


    # combine the two hashes so we remove the kmers in order of frequency
    for key in strain_hash:
        strain_hash[key]=0
        if key in metagenome_hash and metagenome_hash[key] > strain_hash[key]:
            strain_hash[key] = metagenome_hash[key]
        if key in pangenome_hash and pangenome_hash[key] > strain_hash[key]:
            strain_hash[key] = pangenome_hash[key]

#        print("pP " + str(pangenome_hash[key]))
#    print("pan " + str(pangenome_sum))
    pairs = sorted(strain_hash.items(), key=lambda x: x[1], reverse=True)


    # remove them from biggest to smallest (most frequent to least frequent)
    num_scrubbed = float(num_drug_scrubbed)
    scrub = {}
    for pair in pairs:
        if (1-((num_scrubbed+1)/all_kmers)) > min_fraction:
#            print(pair)
            scrub[pair[0]] = pair[1]
            num_scrubbed += 1.0

            if pair[0] in strain_hash:
                del strain_hash[pair[0]]
#                print("removing " + key)
#        else:
#            sys.stderr.write("scrubbed enough " + str(num_scrubbed/all_kmers) + "\n")

    return strain_hash
   
def get_lowest_percentile(df, percentile=0.01, drug_scrub='count_hard'):

    if df['drug_count'].isna().all():
        print('No drug counts found, continuing without drugscrub')
        df['drug_count'] = 0

    if drug_scrub == 'percentile':
        lowest = df[
            (df['reference_count'] <= df['reference_count'].quantile(percentile)) &
            (df['pangenome_count'] <= df['pangenome_count'].quantile(percentile)) &
            (df['metagenome_count'] <= df['metagenome_count'].quantile(percentile)) &
            (df['drug_count'] <= df['drug_count'].quantile(percentile))
        ].copy()

    if drug_scrub == 'count_hard':
        lowest = df[
            (df['reference_count'] <= df['reference_count'].quantile(percentile)) &
            (df['pangenome_count'] <= df['pangenome_count'].quantile(percentile)) &
            (df['metagenome_count'] <= df['metagenome_count'].quantile(percentile)) &
            (df['drug_count'] == 0)
        ].copy()
    return lowest

def main():

    parser = argparse.ArgumentParser(description = "\
    DESCRIPTION: Script will take as input the output from the program kmer_scrub_count \n\
    that lists every kmer in a strain of interest and the frequency of that kmer in a \n\
    set of pangenomes and a set of metagenomes.\n\
    With this program we then filter the set of kmers for the strain to select those that are most informative\n\
    ")

    # the input file
    parser.add_argument("--scrub_count_file", "-s", help = "This is the input file \
    with the kmer counts to the pangenome and metagenomes", required = False)

    parser.add_argument("--scrub_count_list", "-l", help = "A text file containing \
    a list of input files containing kmer counts", required = False)

    parser.add_argument("--min_fraction", "-m", help = "The minimum fraction of  \
    kmers to keep (so don't scrub everything); default 0.04; range (0.0-1.0)", required = False, default = 0.04, type=float)

    parser.add_argument("--independent", "-i", help = "Independently  \
    scrub metagenome and pangenome (without this flag, it scrubs them together so there is definitely -m min_fraction left)", action='store_true')

    parser.add_argument("--output_dir", "-O", help = "Output directory for scrubbed kmer file", required= True)
    parser.add_argument("--basename", '-n', help= "Rename filename")
    parser.add_argument("--keep_equal_rare", action='store_true' ,help = 'keeps all kmers that have the same count as the rarest percentile, \
                        this can lead to larger kmer counts with bad scrubs')
    parser.add_argument("--min_kmers", type=int, default=1000, help = "Fail if fewer than this many \
    kmers remain after the drug scrub (match coverage_depth.py --rare_min_kmers); default 1000")
    parser.add_argument("--allow_few_kmers", action='store_true', help = "Never fail on the drug scrub: \
    write whatever kmers remain (even below --min_kmers) with a warning")

    args = parser.parse_args()
    if args.min_fraction < 0.0 or args.min_fraction > 1.0:
        sys.stderr.write("error --min_fraction (-m) must be between 0.0 and 1.0 (" + str(args.min_fraction) + ")\n")
    if not args.scrub_count_file and not args.scrub_count_list:
        sys.stderr.write("error: one of scrub_count_file or scrub_count_list must be provided.")
    if args.scrub_count_file and args.scrub_count_list:
        sys.stderr.write("error: can provide only one of either scrub_count_file or scrub_count_list.")

    # keeping equally rare kmers as the rarest 1%
    if args.keep_equal_rare:
        df_scrub = pd.read_csv(args.scrub_count_file, sep = '\t')
        df_perc = get_lowest_percentile(df_scrub, percentile = args.min_fraction, drug_scrub= 'count_hard')
        all_kmers = len(df_scrub)                                    
        strain_hash_scrubbed = dict.fromkeys(df_perc['#kmer'])      
    
    
    else:
        scrub_count_files = []
        if args.scrub_count_file:
            scrub_count_files.append(args.scrub_count_file)
        elif args.scrub_count_list:
            with open(args.scrub_count_list) as file:
                for line in file:
                    scrub_count_files.append(line.rstrip())

        strain_hash = {} # n times kmer detected in self genome
        metagenome_hash = {} # n times kmer detected in any scrub metagenome
        pangenome_hash = {} # n times kmer detected in any scrub genome
        drug_genome_hash = {} # n times kmer detected in non-self consortia genomes
        drug_filter = 0 
        all_kmers = 0

        for i, file in enumerate(scrub_count_files):
            # strain_hash and all_kmers should be the same across all files being
            # combined and should not be added up across files

            if i > 0:
                previous_strain_hash = strain_hash

            strain_hash = {} # reset to 0
            all_kmers = 0 # reset to 0

            with open_counts(file) as reader:
                for line in reader:
                    if(not line.startswith('#')): # use # at the beginning to have comments and things
                        content = line.rstrip('\n').split('\t')
                        key = content[0]
                        all_kmers += 1
                        content[1] = int(content[1])
                        content[2] = int(content[2])
                        content[3] = int(content[3])
                        strain_hash[key] = content[1]
                        
        
                        if (content[2] > 0):
                            pangenome_hash[key] = pangenome_hash.get(key, 0) + content[2]
                        if (content[3] > 0):
                            metagenome_hash[key] = metagenome_hash.get(key, 0) + content[3]
        
                        if (len(content) == 5):
                            drug_filter = 1
                            content[4] = int(content[4])        
                            if (content[4] > 0):
                                drug_genome_hash[key] = drug_genome_hash.get(key, 0) + content[4]
                        #strain_hash[key] = content[1]
                        #print("A:" + content[0] + " B:" + content[1] + " C:" + content[2])

            if i > 0:
                if strain_hash != previous_strain_hash:
                    sys.exit("error: input files do not have identical hash and strain hash values.")


        print("#total kmers in strain:" + str(all_kmers) + "," + str(len(strain_hash)) + " pangenome: " + str(len(pangenome_hash)) + " metagenome: " + str(len(metagenome_hash)))


        drug_scrubbed = 0 # how many kmers are scrubbed because they overlap between strains in the same drug
        if (drug_filter): 
            print("#total kmers cross drug:" + str(len(drug_genome_hash)))
            strain_hash = drug_scrub(drug_genome_hash, strain_hash, all_kmers)
            fraction_kmer_remaining_post_drug_scrub = float(len(strain_hash)/float(all_kmers));
            drug_scrubbed = all_kmers - len(strain_hash)
            print("#fraction kmers remaining drug post scrub:" + str(fraction_kmer_remaining_post_drug_scrub))
            print("#drug_scrubbed kmers:" + str(drug_scrubbed))

            # only stop if too few kmers remain to supply the rare kmer set downstream
            if len(strain_hash) < args.min_kmers:
                msg = (f"only {len(strain_hash)} kmers remain after drug scrub (--min_kmers {args.min_kmers}). "
                       "Are your drug strains too similar?")
                if not args.allow_few_kmers:
                    raise Exception("ERROR: " + msg)
                sys.stderr.write("WARNING: " + msg + " Continuing (--allow_few_kmers).\n")

        # drug scrub already used up the -m budget: keep every remaining kmer, no pangenome/metagenome scrub.
        # coverage_depth.py picks the rare set from these by scrub count (lowest count m, up to m+2)
        if len(strain_hash) <= args.min_fraction * all_kmers:
            print("#drug scrub left " + str(len(strain_hash)) + " <= min_fraction of kmers: keeping all, "
                  "no pangenome/metagenome scrub")
            strain_hash_scrubbed = strain_hash
        elif args.independent:
            strain_hash_scrubbed = independent_scrub(args.min_fraction, pangenome_hash, metagenome_hash, strain_hash, all_kmers)
        else:
            strain_hash_scrubbed = joint_scrub(args.min_fraction, pangenome_hash, metagenome_hash, strain_hash, all_kmers, drug_scrubbed) 


    print("#post scrub kmers " + str(len(strain_hash_scrubbed)) + " out of " + str(all_kmers))

    os.makedirs(args.output_dir, exist_ok=True)

    out_name = f"{args.basename}.scrubbed_kmers.gz" if args.basename else "scrubbed_kmers.gz"
    out = gzip.open(os.path.join(args.output_dir, out_name), 'wt')
    out.write("#kmer\n")
    # print scrubbbed kmers that can be redirected to file
    for key in strain_hash_scrubbed:
        print(key, file = out)
    
    out.close()


if __name__ == "__main__":
        main()