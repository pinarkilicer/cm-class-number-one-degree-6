/*
  Non-Galois sextic CM fields K = K_+(sqrt(d)) of CM class number one
  (Algorithm 3.12 of the paper "THE CM CLASS NUMBER ONE PROBLEM
FOR SEXTIC CM FIELDS").

  Input : lines of Belabas' `cubic` output on stdin.
  Output: one line [* d, f(X), d_{K_+}, h_{K_+}, h_K *] per field found.
  Errors and a final summary are written to /dev/stderr.

  Class groups are computed under GRH.
*/

/*
***************** Parse lines from Belabas' cubic output *****************
*/

function ParseIntList(str)
    inner := str[2 .. #str-1];
    parts := Split(inner, ",");
    return [StringToInteger(s) : s in parts];
end function;

function ProcessLine(line)
    raw_parts := Split(line, " ");
    parts := [s : s in raw_parts | s ne ""];

    if #parts lt 3 then
        return [* *], false;
    end if;

    dKplusStr := parts[1];
    coeffStr  := parts[3];

    try
        if dKplusStr[#dKplusStr] eq ":" then
            dKplus_clean := dKplusStr[1 .. #dKplusStr-1];
        else
            dKplus_clean := dKplusStr;
        end if;
        dKplus := StringToInteger(dKplus_clean);

        // A cubic field is cyclic if and only if its discriminant is a square.
        if IsSquare(dKplus) then
            return [* *], true;
        end if;

        // Binary cubic form c0 x^3 + c1 x^2 y + c2 x y^2 + c3 y^3, made monic
        // via X = c0 x: X^3 + c1 X^2 + c0 c2 X + c0^2 c3.
        coeff := ParseIntList(coeffStr);
        c0 := coeff[1]; c1 := coeff[2]; c2 := coeff[3]; c3 := coeff[4];
        monic_coeff := [c3 * c0^2, c0 * c2, c1, 1];

        f_monic := Polynomial(monic_coeff);
        Kplus<z> := NumberField(f_monic);

        return [* dKplus, Kplus, f_monic *], true;
    catch e
        fprintf "/dev/stderr", "PARSE FAILED: %o\n%o\n", line, e;
        return [* *], false;
    end try;
end function;

/*
***************** Construct sextic non-Galois CM fields (containing Q(sqrt(d))) *****************
*/

function SexticCMField(d, Kplus)
    R<X> := PolynomialRing(Kplus);
    f := X^2 - Kplus!d;
    K_rel := ext<Kplus | f>;
    K := AbsoluteField(K_rel);
    return K;
end function;

/*
************************* Discriminant bounds ********************************

  Upper bounds for d_{K_+}, depending on d = d_k and t_K.

  For each t_K, the bound is the largest d_{K_+} satisfying inequality (3.4)
  in the proof of Proposition 3.8, with
      h_K^* = 2^(t_K - 1),
      w_K   = 6 if |d_k| = 3, 4 if |d_k| = 4, and 2 otherwise,
      d_r   = the lower bound of Lemma 3.9 for that t_K:
              |d_k|          if t_K = 1,
              max(p^2,|d_k|) if t_K = 2,
              |d_k|^3        if t_K = 3,
  where p is the prime ramifying in k.

  For d = -4 and d = -8 with t_K in {1, 2} (that is, h_K^* in {1, 2}),
  the sharper residue bound of [Loub07, Theorem 8] is used instead
  (Remark 3.10).
*/

function DiscriminantBoundforCubic(d, tK)
    bound := 0;

    case d:
        when -3:
            if   tK eq 1 then bound := 1.42 * 10^9;
            elif tK eq 2 then bound := 2.13 * 10^9;
            elif tK eq 3 then bound := 3.2  * 10^9; end if;
        when -4:
            if   tK eq 1 then bound := 6.7  * 10^8;
            elif tK eq 2 then bound := 4.1  * 10^9;
            elif tK eq 3 then bound := 3    * 10^9; end if;
        when -7:
            if   tK eq 1 then bound := 8.5  * 10^9;
            elif tK eq 2 then bound := 4.3  * 10^9;
            elif tK eq 3 then bound := 2.2  * 10^9; end if;
        when -8:
            if   tK eq 1 then bound := 1.67 * 10^9;
            elif tK eq 2 then bound := 9.92 * 10^9;
            elif tK eq 3 then bound := 1.3  * 10^9; end if;
        when -11:
            if   tK eq 1 then bound := 4.8  * 10^9;
            elif tK eq 2 then bound := 1.34 * 10^9;
            elif tK eq 3 then bound := 3.65 * 10^8; end if;
        when -19:
            if   tK eq 1 then bound := 2.4  * 10^9;
            elif tK eq 2 then bound := 3.2  * 10^8;
            elif tK eq 3 then bound := 3.94 * 10^7; end if;
        when -43:
            if   tK eq 1 then bound := 8.2  * 10^8;
            elif tK eq 2 then bound := 3.5  * 10^7;
            elif tK eq 3 then bound := 1.1  * 10^6; end if;
        when -67:
            if   tK eq 1 then bound := 4.6  * 10^8;
            elif tK eq 2 then bound := 9.7  * 10^6;
            elif tK eq 3 then bound := 1.2  * 10^5; end if;
        when -163:
            if   tK eq 1 then bound := 1.4  * 10^8;
            elif tK eq 2 then bound := 6.5  * 10^5;
            elif tK eq 3 then bound := 0; end if;   // no fields possible
    end case;
    return bound;
end function;

/*
***************** Elimination steps (Step 2 and 3) *****************
*/

function CheckSplittingCondition(d, cubic_poly, dKplus, tK)
/*
    Step 2 (Lemma 3.11). Returns false if some prime l with
        l^2 < dKplus / (27 |d_k|)        (general case), or
        l^2 < dKplus / 27                (if gcd(|d_k|, dKplus) = 1)
    splits completely in K/Q, and true otherwise.

    For t_K = 3 the prime p ramifying in k splits completely in K_+,
    so gcd(|d_k|, dKplus) = 1. In the other cases the general (weaker)
    bound is used, which is always valid.
*/
    dk := Abs(d);
    den := (tK eq 3) select 27 else 27 * dk;

    for l in PrimesUpTo(Isqrt(dKplus div den) + 1) do
        if l^2 * den ge dKplus then
            break;
        end if;

        // l must split in k.
        if KroneckerSymbol(d, l) ne 1 then
            continue;
        end if;

        // l must be unramified in K_+ with decomposition type (1,1,1) or (3);
        // type (1,2) has Kronecker symbol -1, ramified l has 0.
        if KroneckerSymbol(dKplus, l) ne 1 then
            continue;
        end if;

        // Distinguish (1,1,1) from (3). The index of Z[c0*theta] in O_{K_+}
        // divides c0; if l | c0 the reduction has a repeated root and is
        // never counted as split.
        F := GF(l);
        P_F<x> := PolynomialRing(F);
        roots := Roots(P_F ! cubic_poly);

        if #roots eq 3 then
            return false;
        end if;
    end for;

    return true;
end function;

function DiscardWithSubgroupOfClassGroupOfK(K, h_plus, tK)
/*
    Step 3. With Proof := "Subgroup", Magma returns a subgroup of Cl(K),
    so h_sub divides h_K. If h_sub does not divide h_plus * 2^(tK-1),
    then h_K cannot equal h_plus * 2^(tK-1) and K is discarded.
*/
    GRH_bound := GRHBound(K);
    B := Floor(Min(GRH_bound, 500));

    h_sub := #ClassGroup(K : Bound := B, Proof := "Subgroup");

    return (h_plus * 2^(tK - 1)) mod h_sub ne 0;
end function;

/*
***************** Main function *****************
*/

function main(line)
    d_list := [-3, -4, -7, -8, -11, -19, -43, -67, -163];

    found_fields := [* *];

    data, ok := ProcessLine(line);
    if #data eq 0 then return [* *], ok; end if;

    dKplus  := data[1];
    Kplus   := data[2];
    f_monic := data[3];

    h_plus := 0;   // computed once, only when needed

    for d in d_list do
        R_Kplus<y> := PolynomialRing(Kplus);
        K_rel_temp := ext<Kplus | y^2 - Kplus!d>;
        O_rel := MaximalOrder(K_rel_temp);
        D_rel := Discriminant(O_rel);
        tK := #Factorization(D_rel);

        bound := DiscriminantBoundforCubic(d, tK);

        if bound gt 0 and dKplus lt bound then

            if CheckSplittingCondition(d, f_monic, dKplus, tK) then
                K := SexticCMField(d, Kplus);
                if h_plus eq 0 then
                    h_plus := #ClassGroup(Kplus : Proof := "GRH");
                end if;

                if not DiscardWithSubgroupOfClassGroupOfK(K, h_plus, tK) then
                    // Step 4
                    h_K := ClassNumber(K : Proof := "GRH");

                    if h_K eq h_plus * 2^(tK - 1) then
                        Append(~found_fields, [* d, f_monic, dKplus, h_plus, h_K *]);
                    end if;
                end if;
            end if;
        end if;
    end for;
    return found_fields, true;
end function;

/*
***************** Input loop *****************
*/

n_lines := 0;
n_failed := 0;
n_found := 0;

F := Open("/dev/stdin", "r");

while true do
    line := Gets(F);
    if IsEof(line) then break; end if;
    if #line eq 0 then continue; end if;

    n_lines +:= 1;
    try
        results, ok := main(line);
        if not ok then n_failed +:= 1; end if;
        for res in results do
            print res;
            n_found +:= 1;
        end for;
    catch e
        n_failed +:= 1;
        fprintf "/dev/stderr", "FAILED: %o\n%o\n", line, e;
    end try;
end while;

fprintf "/dev/stderr", "lines read: %o, failed: %o, fields found: %o\n",
    n_lines, n_failed, n_found;

exit;
