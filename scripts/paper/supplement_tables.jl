# Puts the tables that the scripts of record write into the supplementary material.
#
#   julia scripts/paper/supplement_tables.jl                 rewrites supplementary/urban_races_supplementary.tex
#   julia scripts/paper/supplement_tables.jl check           changes nothing; exits with 1 if a table is out of date
#   julia scripts/paper/supplement_tables.jl [check] FILE    the same on another copy of the supplement
#
# In the supplement a generated table sits between two comment lines,
#
#   %%GENERATED review_table_rules.tex
#   ...
#   %%END GENERATED
#
# and this script replaces what is between them by the file of that name in `records/`, line for
# line. So such a table is the output of the script that wrote the file (`review_numbers.jl` or
# `selection_numbers.jl`), and `check` tells whether the supplement still agrees with the records.
# Nothing else in the supplement is read or changed. No package is needed.
#
# Correctness: the loop keeps every line outside a marked region unchanged and in order; inside
# a region it drops the old lines and writes the file's lines once, at the opening marker. A
# region that does not close, a marker inside a region and a file that is missing are errors,
# raised before anything is written.

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const REC = joinpath(ROOT, "records")
const OPENING = "%%GENERATED "
const CLOSING = "%%END GENERATED"

function splice(lines::Vector{String})
    out = String[]
    names = String[]
    inside = false
    for (n, l) in enumerate(lines)
        if startswith(l, OPENING)
            inside && error("line $n: a generated region opens inside another")
            name = strip(l[length(OPENING)+1:end])
            occursin(r"^[A-Za-z0-9_]+\.tex$", name) || error("line $n: not a table file name: $name")
            file = joinpath(REC, name)
            isfile(file) || error("line $n: records/$name does not exist")
            push!(out, l)
            append!(out, readlines(file))
            push!(names, name)
            inside = true
        elseif l == CLOSING
            inside || error("line $n: a generated region closes without having opened")
            push!(out, l)
            inside = false
        elseif !inside
            push!(out, l)
        end
    end
    inside && error("the last generated region does not close")
    return out, names
end

function main(args)
    check = !isempty(args) && args[1] == "check"
    rest = check ? args[2:end] : args
    length(rest) <= 1 || error("usage: supplement_tables.jl [check] [FILE]")
    file = isempty(rest) ? joinpath(ROOT, "supplementary", "urban_races_supplementary.tex") : rest[1]
    old = readlines(file)
    new, names = splice(old)
    if new == old
        println(length(names), " generated tables, all as in records/: ", join(names, ", "))
        return 0
    end
    if check
        println("out of date with records/: ", file)
        return 1
    end
    open(io -> foreach(l -> println(io, l), new), file, "w")
    println("rewritten: ", file, " (", length(names), " generated tables: ", join(names, ", "), ")")
    return 0
end

exit(main(ARGS))
