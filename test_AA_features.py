import pytest

from AA_features import blosum_score
from AA_features import hydrophobicity_change
from AA_features import standardise_AAs
from AA_features import volume_change
from AA_features import charge_change


# Test blosum score 
@pytest.mark.parametrize("a, b, expect", [
    ("G     ", "G  ", 6.0),
    ("  D", "E ", 2.0),
    ("S", "k", 0.0),
    (" h", "W", -2.0),
    ("N", "c", -3.0)
])
def test_blosum_score(a, b, expect):
    output = blosum_score(a, b)
    
    assert output == expect
    assert output == blosum_score(b, a)


# Test hydrophobicity change
@pytest.mark.parametrize("a, b, expect", [
    ("  q", "T", 0.48),
    ("N", "L  ", 2.30),
    ("Y     ", "h", -0.83),
    ("  w     ", "W", 0.00),
    ("F", "R", -2.80)
])
def test_hydrophobicity_change(a, b, expect):
    output = hydrophobicity_change(a, b)
    
    assert output == expect
    assert hydrophobicity_change(a, b) == hydrophobicity_change(b, a) * -1

# Test volume change
@pytest.mark.parametrize("a, b, expect", [
    ("T", "t", 0.0),
    (" C ", "N", 1.0),
    ("D", "f", 78.0),
    ("y  ", "Q", -51.0),
    ("   K", "H", -23.0)
])
def test_volume_change(a, b, expect):
    output = volume_change(a, b)
    
    assert output == expect
    assert volume_change(a, b) == volume_change(b, a) * -1

# Test charge change
@pytest.mark.parametrize("a, b, expect", [
    ("r  ", "D", -2),
    ("  k", "  E", -2),  
    ("R", "A", -1),  
    ("D", "A", +1), 
    ("a", "R", +1),  
    ("D", " K    ", +2),  
    ("A", "G ",  0)
])
def test_volume_change(a, b, expect):
    output = charge_change(a, b)
    
    assert output == expect
    assert charge_change(a, b) == charge_change(b, a) * -1

# Test standardise AAs
@pytest.mark.parametrize("a, b, expect", [
    ("G", "G", ("G", "G")),
    ("d", "e", ("D", "E")),
    (" S ", "K", ("S", "K")),
    ("h", " w ", ("H", "W")),
    ("N", "C", ("N", "C")),
])
def test_standardise_AAs(a, b, expect):
    output = standardise_AAs(a, b)
    assert output == expect


# Test all errors with same inputs:
@pytest.mark.parametrize("func", [
    blosum_score,
    hydrophobicity_change,
    volume_change,
    charge_change,
    standardise_AAs
])
def test_function_errors(func):
    with pytest.raises(TypeError):
        func(1, "P")
    with pytest.raises(TypeError):
        func("V", ["P"])
    with pytest.raises(TypeError):
        func(None, "P")
    with pytest.raises(TypeError):
        func("V", float("nan"))
    with pytest.raises(ValueError):
        func("J", "*")
    with pytest.raises(ValueError):
        func("*", "V")
    with pytest.raises(ValueError):
        func("", "P")
    with pytest.raises(ValueError):
        func("V", "   ")