using BioGeoBEARS
using LinearAlgebra

"Return a small binary tree with six tips."
synthetic_tree() = read_tree("(((P_mariniana_a:1,P_mariniana_b:1):1,(P_mariniana_c:1,P_mariniana_d:1):1):1,(P_mariniana_e:2,P_mariniana_f:2):1);")

"Return small in-memory geographic ranges for `synthetic_tree()`."
function synthetic_tips()
    return TipRanges(
        ["P_mariniana_a", "P_mariniana_b", "P_mariniana_c", "P_mariniana_d", "P_mariniana_e", "P_mariniana_f"],
        ["A", "B", "C", "D"],
        ['1' '0' '0' '0';
         '0' '1' '0' '0';
         '0' '0' '1' '0';
         '0' '0' '0' '1';
         '1' '1' '0' '0';
         '0' '0' '1' '1'],
    )
end

"Return an in-memory stratification compatible with the synthetic inputs."
function synthetic_stratification()
    allowed = [
        trues(4, 4),
        trues(4, 4),
        trues(4, 4),
        Bool[1 1 1 0; 1 1 1 0; 1 1 1 0; 0 0 0 0],
    ]
    multipliers = [Matrix{Float64}(I, 4, 4) .+ 0.05k for k in eachindex(allowed)]
    return Stratification([0.5, 1.5, 2.5, 6.0];
                          areas_allowed = allowed,
                          dispersal_multipliers = multipliers)
end

"Write small parser fixtures to a temporary directory."
function synthetic_fixture_dir()
    dir = mktempdir()
    write(joinpath(dir, "tree.newick"), "(((P_mariniana_a:1,P_mariniana_b:1):1,(P_mariniana_c:1,P_mariniana_d:1):1):1,(P_mariniana_e:2,P_mariniana_f:2):1);\n")
    write(joinpath(dir, "ranges.data"),
          "6 4 (A B C D)\nP_mariniana_a 1000\nP_mariniana_b 0100\nP_mariniana_c 0010\nP_mariniana_d 0001\nP_mariniana_e 1100\nP_mariniana_f 0011\n")
    write(joinpath(dir, "times.txt"), "0.5\n1.5\n2.5\n6\n")
    write(joinpath(dir, "matrix.txt"),
          "\tA\tB\tC\tD\nP_mariniana_a\t20\t2\t10\t1\nP_mariniana_b\t10\t11\t10\t10\n" *
          "P_mariniana_c\t10\t10\t13\t10\nP_mariniana_d\t10\t10\t10\t15\nP_mariniana_e\t11\t10\t10\t10\nP_mariniana_f\t10\t10\t11\t10\n")
    write(joinpath(dir, "areas_allowed.txt"),
          "\tA\tB\tC\tD\n1\t1\t1\t1\n1\t1\t1\t1\n1\t1\t1\t1\n1\t1\t1\t1\n\n" *
          "\tA\tB\tC\tD\n1\t0\t0\t0\n0\t1\t0\t0\n0\t0\t1\t1\n0\t0\t1\t1\n\n" *
          "\tA\tB\tC\tD\n1\t0\t0\t0\n0\t1\t0\t0\n0\t0\t1\t0\n0\t0\t0\t1\nEND\n")
    write(joinpath(dir, "detections.txt"),
          "\tA\tB\tC\tD\nP_mariniana_a\t10\t1\t0\t0\nP_mariniana_b\t0\t1\t0\t0\nP_mariniana_c\t0\t0\t3\t0\n" *
          "P_mariniana_d\t0\t0\t0\t5\nP_mariniana_e\t1\t0\t0\t0\nP_mariniana_f\t0\t1\t0\t0\n")
    write(joinpath(dir, "controls.txt"),
          "\tA\tB\tC\tD\nP_mariniana_a\t20\t2\t10\t1\nP_mariniana_b\t10\t11\t10\t10\nP_mariniana_c\t10\t10\t13\t10\n" *
          "P_mariniana_d\t10\t10\t10\t15\nP_mariniana_e\t11\t10\t10\t10\nP_mariniana_f\t10\t10\t11\t10\n")
    return dir
end
