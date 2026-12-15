# Summarize a CSV file by group, then show it as an aligned table sorted by a numeric column
printf "sample,tissue,reads\nS1,liver,1200\nS2,brain,800\nS3,liver,400\nS4,brain,1000\n" > samples.csv
csvtk summary --groups tissue --fields reads:sum,reads:mean samples.csv
csvtk sort --keys reads:nr samples.csv -o sorted.csv
csvtk pretty sorted.csv
