#Opening the file: Homo sapiens chromosome 1, GRCh38 reference primary assembly | GenBank: CM000663.2
new_file = []
with open('crispr_tool/data/human_dna_sequence.fasta', 'r', encoding='utf-8') as file:
    for line in file:
#Removing the text header starting with '>'       
        if '>' in line:
            continue
        else:
            new_file.append(line.strip('\n'))
#changing it back to a string            
human_dna = ''.join(new_file)
print('Reading the human dna sequence')
print(len(human_dna))
print(human_dna[:500])
        

#Removing all the 'N' which signifies low-reads and is not helpful for building protein blocks

print('N' in human_dna)

cleaned_seq = human_dna.replace('N', '')
print('Dna sequence length after removing N')
print(len(cleaned_seq))
print('First 500 human dna nucleotides')
print(cleaned_seq[:500])
print('Last 100 sequences')
print(cleaned_seq[-100:])


#Forward

#scan for PAM sites on the forward 5' 3', looking for NGG
if 'AGG' in cleaned_seq and 'TGG' in cleaned_seq and 'CGG' in cleaned_seq and 'GGG' in cleaned_seq:
    print('Forward PAM sites found')
else:
    print('No PAMs')


# Getting the indexes of all PAM sites and the list of PAMS
forw_pam_seq = []
forw_pams = [] 
for index, forw_site in enumerate(range(len(cleaned_seq))):
    forw_site = cleaned_seq[forw_site:forw_site+3]
    if forw_site == 'AGG' or forw_site == 'CGG' or forw_site == 'TGG' or forw_site == 'GGG':
        forw_pams.append(index)
        forw_pam_seq.append(forw_site)
    else:
        continue
print('The indexes of the PAM sites found')
print(forw_pams[:30]) 
print('The actual PAM sequences found')
print(forw_pam_seq[:30])     
       
    

# Guide design - To find the 20-nt before all the PAM sites found above on the forward 5' 3'
forw_sg_guide_dna = []

for forw_guide_seq in forw_pams:
    forw_calc_guide_seq = forw_guide_seq - 20
    forw_main_seq = cleaned_seq[forw_calc_guide_seq:forw_calc_guide_seq + 20]
    forw_sg_guide_dna.append(forw_main_seq)
print('The 20-nt before the PAM sites on the forward strand')
print(forw_sg_guide_dna[:5])

# Finding the complement of all the nucleotides on the forward strand 3' 5', i.e., A-T, C-G
forw_complement_dna_list = []
for forw_sequence in forw_sg_guide_dna:
    if 'A' in forw_sequence or 'T' in forw_sequence or 'C' in forw_sequence or 'G' in forw_sequence:
        forw_replace_bp = str.maketrans({'A':'T', 'T':'A', 'C':'G', 'G':'C'})
        forw_complement_seq = forw_sequence.translate(forw_replace_bp)
        forw_complement_dna_list.append(forw_complement_seq)   
print('The complement base pairs of the 20-nt above')       
print(forw_complement_dna_list[:5])


# Creating the reverse complement of all complement on forward strand 5' 3'

forw_reverse_complement = []

for forw_reverse in forw_complement_dna_list:
    forw_dna_seq_reverse = forw_reverse[::-1]
    forw_reverse_complement.append(forw_dna_seq_reverse)
print('The reversed sequences of the complement base pairs on the forward strand')
print(forw_reverse_complement[:5])


# Creating the rna complement from the complements above on the forward strand 5' 3'

forw_rna_complement_list = []

for forw_dna_complement in forw_reverse_complement:
    forw_rna_guide = forw_dna_complement.replace('T', 'U')
    forw_rna_complement_list.append(forw_rna_guide)
print('The rna sequenced from the reversed sequences above')
print(forw_rna_complement_list[:5])
    
    
    
#Backward strand

#scan for PAM sites on the backward 3' 5', looking for CCN
if 'CCA' in cleaned_seq and 'CCG' in cleaned_seq and 'CCC' in cleaned_seq and 'CCT' in cleaned_seq:
    print('Backward strand PAM sites found')
else:
    print('No PAMs')

rev_pam_seq = []
rev_pams = [] 
for index, rev_site in enumerate(range(len(cleaned_seq))):
    rev_site = cleaned_seq[rev_site:rev_site+3]
    if rev_site == 'CCA' or rev_site == 'CCG' or rev_site == 'CCC' or rev_site == 'CCT':
        rev_pams.append(index)
        rev_pam_seq.append(rev_site)
    else:
        continue
print('The indexes of the PAM sites found')
print(rev_pams[:30]) 
print('The actual PAM sequences found')
print(rev_pam_seq[:30])     
       


# Guide design - 
# To find the 20-nt before all the PAM sites found above on the backward 3' 5'

rev_sg_guide_dna = []

for rev_guide_seq in rev_pams:
    rev_calc_guide_seq = rev_guide_seq - 20
    rev_main_seq = cleaned_seq[rev_calc_guide_seq : rev_calc_guide_seq + 20]
    rev_sg_guide_dna.append(rev_main_seq)
print('The 20-nt before the PAM sites on the forward strand')
print(rev_sg_guide_dna[:5])


#Filtering out empty list element

clean_rev_sg_guide_dna = []

for clean in rev_sg_guide_dna:
    if clean != '':
        clean_rev_sg_guide_dna.append(clean)
    else:
        continue
print('Removing the empty sequences because they didn\'t have up to 20 sequneces before them')       
print(clean_rev_sg_guide_dna[:5])

# Finding the complement of all the nucleotides on the forward strand 5' 3', i.e., A-T, C-G
rev_complement_dna_list = []
for rev_sequence in clean_rev_sg_guide_dna:
    if 'A' in rev_sequence or 'T' in rev_sequence or 'C' in rev_sequence or 'G' in rev_sequence:
        rev_replace_bp = str.maketrans({'A':'T', 'T':'A', 'C':'G', 'G':'C'})
        rev_complement_seq = rev_sequence.translate(rev_replace_bp)
        rev_complement_dna_list.append(rev_complement_seq)   
print('The complement base pairs of the 20-nt above')              
print(rev_complement_dna_list[:5])


# Creating the reverse complement of all complement on backward strand 3' 5'

rev_reverse_complement = []

for rev_reverse in rev_complement_dna_list:
    rev_dna_seq_reverse = rev_reverse[::-1]
    rev_reverse_complement.append(rev_dna_seq_reverse)
print('The reversed sequences of the complement base pairs on the backward strand')
print(rev_reverse_complement[:5])


# Creating the rna complement from the complements above on the forward strand 3' 5'

rev_rna_complement_list = []

for rev_dna_complement in rev_reverse_complement:
    rev_rna_guide = rev_dna_complement.replace('T', 'U')
    rev_rna_complement_list.append(rev_rna_guide)
print('The rna sequenced from the reversed sequences above')
print(rev_rna_complement_list[:5])




# Sequence filtering
# To find viable sequences, GC content (40-60%), poly-T sequences, Extreme nucleotide composition

#For forward sequences

forw_corrected_rna_sequences = []
for rna in forw_rna_complement_list:
    g_contents = rna.count('G')
    c_contents = rna.count('C')
    a_contents = rna.count('A')
    u_contents = rna.count('U')
    
    
    #GC content
    gc_contents = round(((g_contents + c_contents)/ len(rna)) * 100) 
    if gc_contents >= 40 and gc_contents <= 60:
        pass
    else:
        continue

    #Poly T
    #Four or more consecutive U nucleotides (UUUU) = flag or reject.  
    if 'UUUU' in rna:
        continue
         
    #Homopolymer flagging
    if ('G' * 5) in rna or ('C' * 5) in rna or ('U' * 5) in rna or ('A' * 5) in rna:
        continue
            
    #Extreme composition
    if a_contents >= 15 or c_contents >= 15 or g_contents >= 15 or u_contents >= 15:
        continue
    
    forw_corrected_rna_sequences.append(rna)
print('Forward strand: The filtered sequence with good GC, no poly-T, or extreme nucleotides')   
print(forw_corrected_rna_sequences[:5])


#For Backward sequences

rev_corrected_rna_sequences = []
for rna in rev_rna_complement_list:
    g_contents = rna.count('G')
    c_contents = rna.count('C')
    a_contents = rna.count('A')
    u_contents = rna.count('U')
    
    #GC content
    gc_contents = round(((g_contents + c_contents)/ len(rna)) * 100) 
    if gc_contents >= 40 and gc_contents <= 60:
        pass
    else:
        continue

    #Poly T
    #Four or more consecutive U nucleotides (UUUU) = flag or reject.  
    if 'UUUU' in rna:
        continue
            
    #Homopolymer flagging
    if ('G' * 5) in rna or ('C' * 5) in rna or ('U' * 5) in rna or ('A' * 5) in rna:
        continue
            
    #Extreme composition
    if a_contents >= 15 or c_contents >= 15 or g_contents >= 15 or u_contents >= 15:
        continue
    
    
    rev_corrected_rna_sequences.append(rna) 
print('Backward: The filtered sequence with good GC, no poly-T, or extreme nucleotides')     
print(rev_corrected_rna_sequences[:5])


#On target scoring

'''
On-target scoring evaluates how efficiently a particular guide RNA is predicted to recognize and cut that intended location.

In other words:
- Does the guide bind its intended target effectively?
- Is the sequence likely to support efficient Cas9 cleavage?
- Does it have characteristics associated with good editing efficiency?
'''


