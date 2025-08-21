sequence = "AACTGAGTCCGGTACGTTGACAGGTCGATAGGTAG"
results = []

for i in range(len(sequence) - 22):
    window = sequence[i : i + 23]
    pam = window[-3:]
    
    if pam[1:] == "GG" and pam[0] in "ATCG":
        gRNA = window[:20]
        print("PAM:", pam)
        print("gRNA:", gRNA)
        print("Position:", i)

        result = {'Position': i, 'gRNA': gRNA, 'PAM': pam}
        results.append(result)
        
import csv

with open('results.csv', mode='w', newline='') as file:
    fieldnames = ['Position', 'gRNA', 'PAM']
    writer = csv.DictWriter(file, fieldnames=fieldnames)
    
    writer.writeheader()  # Write the header row
    writer.writerows(results)  # Write all rows from the list of dicts


with open('results.csv', mode='r') as file:
    reader = csv.DictReader(file)
    for row in reader:
        print(row)


