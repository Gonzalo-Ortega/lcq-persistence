#############################################################################
##  looping_lcs_persistence.g
##
##  Computes, for a finitely presented group G and a class bound c, the
##  abelian groups phi_i(G)/phi_i+1(G) (i=1..c) of the lower central series
##  -- WITH explicit generators -- and the maps induced on these layers by
##  a homomorphism between two such groups.
##
##  This is glue code around the `nq` package (Nickel's implementation of
##  the nilpotent quotient algorithm from Sims, "Computing with Finitely
##  Presented Groups", Chapter 11) and the `polycyclic` package (for Pcp /
##  ExponentsByPcp, needed because the quotients here are usually infinite
##  polycyclic groups, not finite pc-groups). No part of Sims' Chapter 11
##  algorithm itself is reimplemented here.
#############################################################################

if not IsPackageLoaded("nq") then LoadPackage("nq"); fi;
if not IsPackageLoaded("polycyclic") then LoadPackage("polycyclic"); fi;

#############################################################################
##  LCSNilpotentQuotientData(G, classBound)
##
##  Returns a record with:
##    .epi   : the epimorphism G -> Q = G/phi_{classBound+1}(G)
##    .Q     : the (polycyclic) quotient group
##    .lcs   : the list [phi_1(Q), phi_2(Q), ..., phi_{classBound+1}(Q)]
##             (phi_1(Q) = Q itself, phi_{classBound+1}(Q) = 1)
##    .pcps  : a list, pcps[i] = Pcp(lcs[i], lcs[i+1]), the layer-i
##             generating sequence, for i = 1 .. classBound
##    .ranks : a plain list of integers, ranks[i] = free rank of layer i
##    .torsion : a plain list of lists, torsion[i] = relative orders of
##               layer i's generators (0 = infinite/free, >0 = torsion)
#############################################################################
LCSNilpotentQuotientData := function(G, classBound)
    local epi, Q, lcs, pcps, ranks, torsion, i, p, ords, r, o, nqClass,
          helperF, helperEpi;
    # Trivial group case
    if Length(GeneratorsOfGroup(G)) = 0 then
        helperF := FreeGroup(1);
        helperEpi := NqEpimorphismNilpotentQuotient(helperF / [ helperF.1 ], 1);
        Q := Image(helperEpi);
        epi := GroupHomomorphismByImages(G, Q, [], []);
    else
        # Cyclic of one generator case
        if Length(GeneratorsOfGroup(G)) = 1 then
            nqClass := 1;
        else
            nqClass := classBound;
        fi;
        epi := NqEpimorphismNilpotentQuotient(G, nqClass);
        Q := Image(epi);
    fi;
    lcs := LowerCentralSeries(Q);
    pcps := []; # Polycyclic generating sequence
    ranks := [];
    torsion := [];
    for i in [1 .. classBound] do
        if i+1 > Length(lcs) then
            # the series already reached the trivial group before classBound
            Add(pcps, Pcp(lcs[Length(lcs)], lcs[Length(lcs)]));
            Add(ranks, 0);
            Add(torsion, []);
        else
            p := Pcp(lcs[i], lcs[i+1]);
            Add(pcps, p);
            ords := RelativeOrdersOfPcp(p);
            r := 0;
            Add(torsion, List(ords, x -> x));
            for o in ords do
                if o = 0 then r := r + 1; fi;
            od;
            Add(ranks, r);
        fi;
    od;
    return rec(epi := epi, Q := Q, lcs := lcs, pcps := pcps,
               ranks := ranks, torsion := torsion);
end;

#############################################################################
##  LCSInducedMaps(dataT, filtrationImages, dataTp1, classBound)
##
##  dataT, dataTp1 : records returned by LCSNilpotentQuotientData for G_t
##                    and G_{t+1}
##  filtrationImages : a list of words in G_{t+1}'s generators, one per
##                      generator of G_t, describing the filtration
##                      homomorphism f : G_t -> G_{t+1}
##
##  Returns a plain GAP list of length classBound. Entry i is a plain list
##  of lists of INTEGERS: the matrix of the induced map on layer i,
##  expressed as   row = index of a layer-i generator of G_t,
##                 col = coordinate in dataTp1's layer-i pcgs.
##  (I.e. matrix[row] = ExponentsByPcp(...) for the image of that
##  generator -- a full row per source generator, exactly as printed in
##  the validation script.)
#############################################################################
LCSInducedMaps := function(dataT, filtrationImages, dataTp1, classBound)
    local mgi, weight1_Qt, imagesInQtp1, h, result, i, layerMatrix,
          gi, g, himg, row;
    mgi := MappingGeneratorsImages(dataT.epi);
    weight1_Qt := mgi[2];
    imagesInQtp1 := List(filtrationImages, w -> Image(dataTp1.epi, w));
    h := GroupHomomorphismByImages(dataT.Q, dataTp1.Q, weight1_Qt, imagesInQtp1);
    if h = fail then
        Error("Could not build induced homomorphism -- check that ",
              "filtrationImages really defines a homomorphism G_t -> G_{t+1}");
    fi;
    result := [];
    for i in [1 .. classBound] do
        layerMatrix := [];
        for gi in [1 .. Length(dataT.pcps[i])] do
            g := dataT.pcps[i][gi];
            himg := Image(h, g);
            row := ExponentsByPcp(dataTp1.pcps[i], himg);
            Add(layerMatrix, List(row, x -> x));
        od;
        Add(result, layerMatrix);
    od;
    return result;
end;

#############################################################################
##  Small accessors, used from Python because Sage's libgap treats
##  `obj.foo` as "call global GAP function foo(obj)" rather than GAP
##  record-component access -- these give an unambiguous function-call
##  route to the two plain-data fields of an LCSNilpotentQuotientData
##  record.
#############################################################################
LCSData_Ranks := function(d) return d.ranks; end;
LCSData_Torsion := function(d) return d.torsion; end;
