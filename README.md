MACOS installation

gcc: brew install gcc  

python3 -m pip install sympy numpy scipy pandas

gfortran -std=legacy \                         
    -fallow-argument-mismatch \
    -fno-align-commons \
    -O0 \
    -fcheck=bounds \
    -ffpe-trap=invalid,zero,overflow \
    catar.f -o catar


To use: python3 catar_parameters.py \                  
    --z 82 \  #proton number here
    --mass 207 \ #mass number here
    --shell K \ #electron shell
    --binding 88005 \ #electron binding energy in ev
    --energy 1063.656 \ #transition energy in keV
    --multipoles M4 E5 #multipolarity
