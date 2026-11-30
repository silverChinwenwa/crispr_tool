valid_dna_sequence = 'AGTCTTCCAAGGCGATCGATTAGC'
invalid_dna_sequence = 'AXCTGHARCXGCARGTVCGTAXXA'

print(len(valid_dna_sequence))
print(len(invalid_dna_sequence))

#check GC content
g_content = valid_dna_sequence.count('G')
print(g_content)

c_content = valid_dna_sequence.count('C')
print(c_content)

#calculate GC percent
gc_percent = ((g_content + c_content) / 24) * 100
print(f'{gc_percent} %')

#Checking for valid DNA sample

def check_dna(test_dna):
    if set(test_dna).issubset('AGTC'):
        return 'Valid DNA'
    else:
        return 'Invalid DNA'
    
print(check_dna('AAGTCAT'))    
print(check_dna('ASGRTCK'))

#Using FASTA file from NCBI
fasta_file = 'crispr_tool/data/sequence.fasta.txt'
with open(fasta_file, 'r', encoding='utf-8') as fasta_seq:
    for dna in fasta_seq:
        clean_dna = dna.strip()
        
        if clean_dna or clean_dna.startswith('>'):
            continue

        if set(clean_dna.upper()).issubset('AGTC'):
            print('Valid DNA')
        else:
            print('Invalid DNA')
            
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
print(human_dna[:100])
        

#Removing all the 'N' which signifies low-reads and is not helpful for building protein blocks

print('N' in human_dna)

cleaned_seq = human_dna.replace('N', '')
print(len(cleaned_seq))
print(cleaned_seq[:200])
print(cleaned_seq[-100:])

#scan for PAM sites
if 'AGG' in cleaned_seq or 'TGG' in cleaned_seq or 'CGG' in cleaned_seq or 'GGG' in cleaned_seq:
    print('PAM sites found')
 
#count = 0   
#for site in cleaned_seq:
    #count += 1
if 'AGG' in cleaned_seq:
    print('AGG PAM found')
    print(cleaned_seq.index('AGG'))
else:
    print('No AGG PAM found')
    
    
if 'TGG' in cleaned_seq:
    print('TGG PAM found')
    print(cleaned_seq.index('TGG'))
else:
    print('No TGG PAM found')
        
if 'CGG' in cleaned_seq:
    print('CGG PAM found')
    print(cleaned_seq.index('CGG'))
else:
    print('No CGG PAM found')
    
if 'GGG' in cleaned_seq:
    print('GGG PAM found')
    print(cleaned_seq.index('GGG'))
else:
    print('No GGG PAM found')
        
        
#Guide design   
    




