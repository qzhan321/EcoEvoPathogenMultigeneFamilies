#require python 3.6 or above
# usage
# python writeParameters.py -i <paramExampleFile> -p <paraList> -n <run number>
import csv,random
from optparse import OptionParser
import os.path

parser = OptionParser()
parser.add_option("-p", "--parameters", dest="paraList",\
					help="csv file for all the parameter combinations", metavar="FILE")
parser.add_option("-i", "--input", dest="paramExampleFile",\
					help="input template file", metavar="FILE")
parser.add_option("-n", "--number", dest="outNumber",type = "int",\
					help="the run number")
parser.add_option("-s", "--seasonality", dest="seasonality",action = "store_true",\
					help="whether running seasonality or not", default = False)
parser.add_option("-r", "--rep", dest="repNumber",type = "int",\
					help="define how many replications of control is run")
parser.add_option("-a", "--rep-start", dest="repStart",type = "int", default = 0,\
					help="index assigned to the first replicate (default: 0)")
parser.add_option("-x", "--prefix", dest="prefix",type = "string",\
					help="prefix for output filenames")
parser.add_option("-o", "--openness", dest="openness",type = "string",\
					help="the spatial configuration of the system")
                  
(options, args) = parser.parse_args()


if __name__ == "__main__":
	#step 1 read in parameter combination file
	allParamFile = open(options.paraList,newline = '')
	allParam = csv.DictReader(allParamFile)
	
	#step 2 read in input file template
	prototype = open(options.paramExampleFile,"r").read()
	
	#iterate through the list and find the correct run number
	for row in allParam:
	  if os.path.isfile(row['DAILY_BITING_RATE_DISTRIBUTION']):
	    f = open(row['DAILY_BITING_RATE_DISTRIBUTION'], newline = '')
	    db = csv.reader(f)
	    dbVec = []
	    for y in db:
	      dbVec.append(y[1])
	  if row['No'] == str(options.outNumber):
	    for r in range(options.repStart, options.repStart + options.repNumber):
	      if options.seasonality:
	        row['DAILY_BITING_RATE_DISTRIBUTION'] = ','.join(dbVec)
	        hspVec2=[180,300]
	      else:
	        row['DAILY_BITING_RATE_DISTRIBUTION'] = []
	        hspVec2=[180,360]
	      row['RANDOM_SEED'] = random.randint(1,10000000000)
	      row['HOST_SAMPLING_PERIOD'] = hspVec2
	      row['ECTOPIC_RECOMBINATION_RATE']=[float(row['ECTOPIC_RECOMBINATION_RATE_A']), float(row['ECTOPIC_RECOMBINATION_RATE_BC'])]
	      row['FUNCTION_CATEGORY']=[float(row['FUNCTION_CATEGORY_A']), float(row['FUNCTION_CATEGORY_BC'])]
	      row['DURATION_CATEGORY']=[float(row['DURATION_CATEGORY_A']), float(row['DURATION_CATEGORY_BC'])]
	      row['GROUP_GENE_RATIOS']=[float(row['GROUP_GENE_RATIOS_A']), float(row['GROUP_GENE_RATIOS_BC'])]
	      if options.openness == "semi-open":
	        row['N_HOSTS']=[int(row['N_HOSTS_POP1']), int(row['N_HOSTS_POP2'])] 
	        row['DISTANCE_MAT']=[[float(row['DISTANCE_MAT_POP1_TO_POP1']),float(row['DISTANCE_MAT_POP1_TO_POP2'])],[float(row["DISTANCE_MAT_POP2_TO_POP1"]),float(row['DISTANCE_MAT_POP2_TO_POP2'])]]
	        row['BITING_RATE_MEAN']=[[float(row['BITING_RATE_MEAN_POP1'])], [float(row['BITING_RATE_MEAN_POP2'])]]
	        row['N_INITIAL_INFECTIONS']=[[int(row['N_INITIAL_INFECTIONS_POP1'])],[int(row['N_INITIAL_INFECTIONS_POP2'])]]
	        row['BITING_RATE_RELATIVE_AMPLITUDE']=[row['BITING_RATE_RELATIVE_AMPLITUDE_POP1'], row['BITING_RATE_RELATIVE_AMPLITUDE_POP2']]
	        row['BITING_RATE_PEAK_PHASE']=[row['BITING_RATE_PEAK_PHASE_POP1'], row['BITING_RATE_PEAK_PHASE_POP2']]
	      else:
	        row['N_HOSTS']=[int(row['N_HOSTS'])]
	        row['DISTANCE_MAT']=[[1]]
	        row['BITING_RATE_RELATIVE_AMPLITUDE']=[row['BITING_RATE_RELATIVE_AMPLITUDE']]
	        row['BITING_RATE_PEAK_PHASE']=[row['BITING_RATE_PEAK_PHASE']]
	      row['SAMPLE_DB_FILENAME'] = options.prefix + "_" + row['No'] + "_r" + str(r) + "_sd.sqlite"
	      out = open(options.prefix + "_" + row['No'] + "_r" + str(r) +  "_input.py", "w")
	      out.write(prototype.format(**row))
	      out.close()
	    break
