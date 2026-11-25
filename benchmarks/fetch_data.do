clear all
cd "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data"

webuse lutkepohl2, clear
save lutkepohl2.dta, replace
export delimited using "lutkepohl2.csv", replace

webuse grunfeld, clear
save grunfeld.dta, replace
export delimited using "grunfeld.csv", replace

webuse abdata, clear
save abdata.dta, replace
export delimited using "abdata.csv", replace

di "ALL_DOWNLOADED_OK"
