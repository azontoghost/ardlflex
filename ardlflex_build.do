*! ardlflex_build.do -- Compile ardlflex_mata.mata into lardlflex.mlib
*! Run once from the ardlflex package directory if you want a compiled .mlib library.
*! (Note: ardlflex.ado also auto-loads ardlflex_mata.mata on demand if .mlib is absent.)

version 16.0
clear all

do ardlflex_mata.mata

mata:
    mata mlib create lardlflex, replace
    mata mlib add lardlflex ardlflex_*()
    mata mlib index
end

di as result "Successfully compiled lardlflex.mlib."
