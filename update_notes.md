# Update goals

The purpose of the update is to

- Allow `--dim=<even-integer>` option values
- While at it, allow `--dim=<non-integer>` values
- Update help and .md files to give better mathematical and technical details

# Allowing fractional and detecting even integer dimensions

The original version of the code accepts only integer dimensions by using 
`boost`'s option parser. I changed the code so that it asks for `std::string` 
from the option parser, and then parses it into `Dimension` structure. This
structure contains information on whether dimension is integer, even, and 
holds the `Bigfloat` value for `nu`, as well as integer values `nu_int` and `dim_int`
when they are available.

# Allowing even dimensions

The main part of the recursion algorithm is hidden in the constructor 
of `Residues`. I have created an overload which takes `int64_t nu` and 
uses the appropriate new code for even dimension. This also required 
adding some new fields into `Residues`. The meaning of the pre-existing
fields in even dimensional case is also different.

`Residues` are only used in `compute_blocks`, where they are constructed and 
then `fill_result` is applied to them. Fill result produces something which 
containes `Delta_Fraction`'s so we can teach `Delta_Fraction` to support double
poles and `fill_result` to operate on our new `Residues`.

## `fill_result` details

It is probably the easiest to write two implementations of `fill_result` 
depending on the value of `dim`.

## `Delta_Fraction` details

We need `Delta_Fraction` to support both double poles and single poles in the
same linear combination. 

We have two options for parts of the code that operate on `Delta_Fraction`: 

- have two implementations: the current one, and the one supporting double 
  poles, and use the appropriate one depending on the dimensionality.
- just update the current implementation to support double poles and use it all 
  the time.

The first option is pretty stupid, so let's not do that. 

The code that needs to be modified is just the pole shifting code since
`shift_blocks` already produces a list of polynomials, and starting from there
we don't really care about the poles. 

## List of toppish-level functions to fix

So to summarize, here we need to modify

- Constructor of `Residues`
- `fill_result`
- `Delta_Fraction`
- `shift_blocks`
