# The keys of DHSVM's input file

`keys.csv`: every key that the C source of
[pnnl/DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL) at `e6f333d` looks for
in its input file: the section, the key in capitals as DHSVM compares it, and
the file and line under `DHSVM/sourcecode/` where the key stands. `%d` stands
for a number, such as that of a class.

`scripts/acceptance/t16_input_set.py` makes the list from the source
(`dhsvm_keys`) and stops when the two differ. The licence of DHSVM-PNNL is in
[LICENSES/DHSVM-PNNL.txt](../../../LICENSES/DHSVM-PNNL.txt).

`tests/test_dhsvm_input.py` compares the keys that casewright writes with it.
