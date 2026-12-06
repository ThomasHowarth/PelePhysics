"""Utility functions used across ceptr."""

import copy
from collections import Counter
from math import isclose, log

import numpy as np

import ceptr.constants as cc
import ceptr.writer as cw

# Largest |exponent| allowed for an exp(-g/RT) factor or a partial product of
# such factors in the Kc product form (double overflows at about 709), and
# temperature range on which it is checked (see kc_product_plan). Below
# KC_T_LOW, which is under the validity range of the thermo polynomials, the
# exp of the summed exponent is always used.
KC_PRODUCT_LIMIT = 600.0
KC_T_LOW = 200.0
KC_T_HIGH = 10000.0


def intersection(lst1, lst2):
    """Return the items of lst1 that are in lst2, once each, in lst1's order."""
    in_lst2 = set(lst2)
    return list(dict.fromkeys(x for x in lst1 if x in in_lst2))


def sc_cutoff(exponent):
    """Return cutoff for sc when using a fractional exponent."""
    if exponent < 0:
        return "1e-16"
    else:
        return "0.0"


def qss_sorted_phase_space(mechanism, species_info, reaction, reagents, syms=None):
    """Get string of phase space."""
    record_symbolic_operations = True
    if syms is None:
        record_symbolic_operations = False

    if bool(reaction.orders):
        list_ord = list(reaction.orders.keys())
        for spec in list_ord:
            if spec not in reagents:
                reagents[spec] = 0.0

    if reaction.third_body:
        if len(reaction.third_body.efficiencies) == 1:
            if isclose(reaction.third_body.default_efficiency, 0.0):
                reagents = copy.deepcopy(
                    dict(
                        sum(
                            (
                                Counter(x)
                                for x in [
                                    reagents,
                                    reaction.third_body.efficiencies,
                                ]
                            ),
                            Counter(),
                        )
                    )
                )
    phi = []
    if record_symbolic_operations:
        phi_smp = []
    dict_species = {v: i for i, v in enumerate(species_info.all_species_list)}
    sorted_reagents = sorted(reagents.keys(), key=lambda v: dict_species[v])
    n_species = species_info.n_species

    for symbol in sorted_reagents:
        coefficient = reagents[symbol]
        if bool(reaction.orders):
            order = reaction.orders[symbol]
        else:
            order = coefficient
        if symbol in species_info.qssa_species_list:
            if float(order) == 1.0:
                conc = f"sc_qss[{species_info.ordered_idx_map[symbol] - n_species}]"
                if record_symbolic_operations:
                    conc_smp = syms.sc_qss_smp[
                        species_info.ordered_idx_map[symbol] - n_species
                    ]
            else:
                if order.is_integer():
                    conc = "*".join(
                        [f"sc_qss[{species_info.ordered_idx_map[symbol] - n_species}]"]
                        * int(order)
                    )
                elif float(order) == 0.5:
                    conc = (
                        "std::sqrt(std::max(sc_qss"
                        f"[{species_info.ordered_idx_map[symbol] - n_species}],"
                        f" {sc_cutoff(0.5)}))"
                    )
                else:
                    conc = (
                        "pow(sc_qss[std::max("
                        f"{species_info.ordered_idx_map[symbol] - n_species}],"
                        f" {sc_cutoff(order)}), {float(order):f})"
                    )
                if record_symbolic_operations:
                    conc_smp = pow(
                        syms.sc_qss_smp[
                            species_info.ordered_idx_map[symbol] - n_species
                        ],
                        float(order),
                    )
            phi += [conc]
            if record_symbolic_operations:
                phi_smp += [conc_smp]
        else:
            if float(order) == 1.0:
                conc = f"sc[{species_info.ordered_idx_map[symbol]}]"
                if record_symbolic_operations:
                    conc_smp = syms.sc_smp[species_info.ordered_idx_map[symbol]]
            else:
                if float(order) == 2.0:
                    conc = (
                        f"(sc[{species_info.ordered_idx_map[symbol]}] *"
                        f" sc[{species_info.ordered_idx_map[symbol]}])"
                    )
                    if record_symbolic_operations:
                        conc_smp = (
                            syms.sc_smp[species_info.ordered_idx_map[symbol]]
                            * syms.sc_smp[species_info.ordered_idx_map[symbol]]
                        )
                elif order.is_integer():
                    conc = "*".join(
                        [f"sc[{species_info.ordered_idx_map[symbol]}]"] * int(order)
                    )
                    if record_symbolic_operations:
                        conc_smp = syms.sc_smp[
                            species_info.ordered_idx_map[symbol]
                        ] ** int(order)
                elif float(order) == 0.5:
                    conc = (
                        f"std::sqrt(std::max(sc[{species_info.ordered_idx_map[symbol]}],"
                        f" {sc_cutoff(0.5)}))"
                    )
                    if record_symbolic_operations:
                        conc_smp = pow(
                            syms.sc_smp[species_info.ordered_idx_map[symbol]],
                            float(order),
                        )
                else:
                    conc = (
                        f"pow(std::max(sc[{species_info.ordered_idx_map[symbol]}],"
                        f" {sc_cutoff(order)}), {float(order):f})"
                    )
                    if record_symbolic_operations:
                        conc_smp = pow(
                            syms.sc_smp[species_info.ordered_idx_map[symbol]],
                            float(order),
                        )
            phi += [conc]
            if record_symbolic_operations:
                phi_smp += [conc_smp]
    if not record_symbolic_operations:
        return "*".join(phi)
    else:
        if syms.remove_1:
            out_smp = 1
        else:
            out_smp = 1.0
        for phi_val_smp in phi_smp:
            out_smp *= phi_val_smp
        out_smp = syms.convert_symb_to_int(out_smp)
        return "*".join(phi), out_smp


def phase_space_units(reagents):
    """Return dimension for phase space."""
    dim = 0.0
    for _, coefficient in reagents.items():
        dim += float(coefficient)
    return dim


def prefactor_units(units, exponent):
    """Return prefactor units."""
    return units**exponent / cc.ureg.second


def activation_energy_units():
    """Return activation energy units."""
    return cc.ureg.cal / cc.ureg.mole


def is_remove_forward(reaction_info, idx):
    """Return if the reaction is in the removed list."""
    return idx in reaction_info.remove_id_list


def mole_change(reaction):
    """Return the moles of products minus the moles of reactants."""
    dim = 0
    for coefficient in reaction.reactants.values():
        dim -= coefficient
    for coefficient in reaction.products.values():
        dim += coefficient
    return dim


def refc_power(power, syms=None):
    """Return refC**power as a C++ expression, and as a symbol with syms.

    Negative powers are written with refCinv, and power 0 gives "".
    """
    base = "refC" if power > 0 else "refCinv"
    n = abs(power)
    if n == 0:
        conversion = ""
    elif n == 1:
        conversion = base
    elif n.is_integer():
        conversion = "(" + " * ".join([base] * int(n)) + ")"
    else:
        conversion = f"pow(std::max({base}, {sc_cutoff(n)}), {n:f})"
    if syms is None:
        return conversion

    conversion_smp = 1 if syms.remove_1 else 1.0
    if n != 0:
        base_smp = syms.refC_smp if power > 0 else syms.refCinv_smp
        conversion_smp *= base_smp ** (int(n) if n.is_integer() else n)
    return conversion, syms.convert_symb_to_int(conversion_smp)


def fkc_conv_inv(mechanism, species_info, reaction, syms=None):
    """Return the conversion of Kp to 1/Kc, refC**(-mole change)."""
    return refc_power(-mole_change(reaction), syms)


def kc_conv(mechanism, reaction):
    """Return the conversion of Kp to Kc, refC**(mole change)."""
    return refc_power(mole_change(reaction))


def sorted_kc(mechanism, species_info, reaction):
    """Return sorted kc."""
    conv = kc_conv(mechanism, reaction)
    expterm = kc_exp(mechanism, species_info, reaction, 1)
    if conv:
        return conv + " * " + expterm
    else:
        return expterm


def kc_net_coefficients(reaction):
    """Return the net stoichiometric coefficient (reactants - products)."""
    net = {}
    for symbol, coefficient in reaction.reactants.items():
        net[symbol] = net.get(symbol, 0.0) + coefficient
    for symbol, coefficient in reaction.products.items():
        net[symbol] = net.get(symbol, 0.0) - coefficient
    return {s: nu for s, nu in net.items() if nu != 0.0}


def gibbs_rt(mechanism, symbol, temperatures):
    """Return g/(RT) of a species at the given temperatures.

    Uses the species thermo polynomials, extrapolated outside their range
    exactly as the generated gibbs() does.
    """
    import cantera as ct

    thermo = mechanism.species(symbol).thermo
    return np.array(
        [
            thermo.h(t) / (ct.gas_constant * t) - thermo.s(t) / ct.gas_constant
            for t in temperatures
        ]
    )


def kc_product_plan(mechanism, species_info):
    """Decide where Kc can be written as a product of exp(-g/RT) factors.

    A product of per-species factors equals exp of the summed exponent, but
    the factors and the partial products can overflow where the sum does
    not (|g/RT| grows like 1/T at low temperature, with either sign). The
    product form is therefore used only on a temperature interval
    [t_low, t_high] on which every factor, and every partial product in the
    chosen factor order, stays below exp(KC_PRODUCT_LIMIT). The interval and
    the orders are checked on a temperature grid here, when the code is
    generated. Outside the interval, and in single precision, the generated
    code falls back to the exp of the summed exponent.

    Returns (t_low, t_high, orders), where orders maps a reaction's net
    coefficients to its ordered factors [(symbol, +-1), ...] for sign = -1
    (+1: inv_ge, -1: ge), or to None if no safe order was found.
    """
    if getattr(species_info, "kc_plan", None) is not None:
        return species_info.kc_plan

    grid = np.concatenate(
        [np.arange(KC_T_LOW, 1000.0, 1.0), np.arange(1000.0, KC_T_HIGH + 1.0, 10.0)]
    )
    species = species_info.nonqssa_species_list + species_info.qssa_species_list
    g = {s: gibbs_rt(mechanism, s, grid) for s in species}

    # Contiguous temperature interval around 1000 K where all |g/RT| are small
    ok = np.max(np.abs(np.array(list(g.values()))), axis=0) <= KC_PRODUCT_LIMIT
    mid = int(np.searchsorted(grid, 1000.0))
    lo = mid
    while lo > 0 and ok[lo - 1]:
        lo -= 1
    hi = mid
    while hi < len(grid) - 1 and ok[hi + 1]:
        hi += 1
    if not ok[mid]:
        species_info.kc_plan = (None, None, {})
        return species_info.kc_plan
    window = slice(lo, hi + 1)

    orders = {}
    for reaction in mechanism.reactions():
        net = kc_net_coefficients(reaction)
        key = tuple(sorted(net.items()))
        if key in orders or not all(float(nu).is_integer() for nu in net.values()):
            continue
        # exp(-sum(nu * g)): nu > 0 -> ge (exponent -g), nu < 0 -> inv_ge (+g)
        factors = []
        for symbol in sorted(net, key=lambda s: species_info.ordered_idx_map[s]):
            nu = int(net[symbol])
            factors += [(symbol, -1 if nu > 0 else 1)] * abs(nu)
        partial = np.zeros(hi + 1 - lo)
        order, worst = [], 0.0
        while factors:
            # greedy: next factor keeping the partial exponent smallest
            best = min(
                range(len(factors)),
                key=lambda k: np.max(
                    np.abs(partial + factors[k][1] * g[factors[k][0]][window])
                ),
            )
            symbol, direction = factors.pop(best)
            partial = partial + direction * g[symbol][window]
            worst = max(worst, float(np.max(np.abs(partial))))
            order.append((symbol, direction))
        orders[key] = order if worst <= KC_PRODUCT_LIMIT else None

    species_info.kc_plan = (float(grid[lo]), float(grid[hi]), orders)
    return species_info.kc_plan


def kc_exp_parts(mechanism, species_info, reaction, sign):
    """Return (product form or None, exp form) of exp(sign * kc exponent).

    The exponent is sorted_kc_exp_arg: sum(nu * g_RT) over reactants minus
    the same over products. The product form uses ge[i] = exp(-g_RT[i]) and
    inv_ge[i] = 1 / ge[i] (ge_qss / inv_ge_qss for QSS species); it is None
    for reactions with non-integer net coefficients or without a safe factor
    order (see kc_product_plan).
    """
    exparg = sorted_kc_exp_arg(mechanism, species_info, reaction)
    exp_form = f"exp({exparg})" if sign > 0 else f"exp(-({exparg}))"
    _, _, orders = kc_product_plan(mechanism, species_info)
    order = orders.get(tuple(sorted(kc_net_coefficients(reaction).items())))
    if not order:
        return None, exp_form

    def ref(symbol, direction):
        array = "inv_ge" if direction * -sign > 0 else "ge"
        if symbol in species_info.qssa_species_list:
            i = species_info.ordered_idx_map[symbol] - species_info.n_species
            return f"{array}_qss[{i}]"
        return f"{array}[{species_info.ordered_idx_map[symbol]}]"

    return " * ".join(ref(s, d) for s, d in order), exp_form


def kc_exp(mechanism, species_info, reaction, sign):
    """Return exp(sign * kc exponent) as C++ code.

    Uses the product of shared exp(-g/RT) factors when kc_fast (see
    write_gibbs_exp) holds, and the exp of the summed exponent otherwise.
    """
    product, exp_form = kc_exp_parts(mechanism, species_info, reaction, sign)
    if product is None:
        return exp_form
    return f"(kc_fast ? ({product}) : {exp_form})"


def write_gibbs_exp(fstream, mechanism, species_info, g_rt="g_RT", g_rt_qss="g_RT_qss"):
    """Write kc_fast and the per-species exp(-g/RT) factors used by kc_exp."""
    t_low, t_high, _ = kc_product_plan(mechanism, species_info)
    if t_low is None:
        cw.writer(fstream, "constexpr bool kc_fast = false;")
    else:
        cw.writer(
            fstream,
            cw.comment(
                "Kc from shared exp(-g/RT) factors where no factor or partial"
                " product can overflow (checked by CEPTR on this T range);"
                " exp of the sum otherwise and in single precision"
            ),
        )
        cw.writer(
            fstream,
            "const bool kc_fast = sizeof(amrex::Real) == sizeof(double) &&"
            f" T >= {t_low:.1f} && T <= {t_high:.1f};",
        )
    for n, src, sfx in (
        (species_info.n_species, g_rt, ""),
        (species_info.n_qssa_species, g_rt_qss, "_qss"),
    ):
        if n == 0:
            continue
        cw.writer(fstream, f"amrex::Real ge{sfx}[{n}] = {{}}, inv_ge{sfx}[{n}] = {{}};")
        cw.writer(fstream, "if (kc_fast) {")
        cw.writer(fstream, f"for (int i = 0; i < {n}; ++i) {{")
        cw.writer(fstream, f"ge{sfx}[i] = exp(-{src}[i]);")
        cw.writer(fstream, f"inv_ge{sfx}[i] = 1.0 / ge{sfx}[i];")
        cw.writer(fstream, "}")
        cw.writer(fstream, "}")


def sorted_kc_exp_arg(mechanism, species_info, reaction, syms=None):
    """Return sorted kc exponent argument."""
    record_symbolic_operations = True
    if syms is None:
        record_symbolic_operations = False
    terms = []
    if record_symbolic_operations:
        terms_smp = []
    for _ in range(species_info.n_species):
        terms.append("")
        if record_symbolic_operations:
            terms_smp.append(0.0)
    terms_qss = []
    if record_symbolic_operations:
        terms_qss_smp = []
    for _ in range(species_info.n_qssa_species):
        terms_qss.append("")
        if record_symbolic_operations:
            terms_qss_smp.append(0.0)

    for symbol, coefficient in reaction.reactants.items():
        if coefficient == 1.0:
            factor = " + "
            if record_symbolic_operations:
                factor_smp = 1.0
        else:
            factor = f" + {coefficient:f}*"
            if record_symbolic_operations:
                factor_smp = coefficient

        if symbol in species_info.qssa_species_list:
            i = species_info.ordered_idx_map[symbol] - species_info.n_species
            terms_qss[i] += f"{factor}g_RT_qss[{i}]"
            if record_symbolic_operations:
                factor_smp = syms.convert_symb_to_int(factor_smp)
                terms_qss_smp[i] += factor_smp * syms.g_RT_qss_smp[i]
        else:
            i = species_info.ordered_idx_map[symbol]
            terms[i] += f"{factor}g_RT[{i}]"
            if record_symbolic_operations:
                factor_smp = syms.convert_symb_to_int(factor_smp)
                terms_smp[i] += factor_smp * syms.g_RT_smp[i]

    for symbol, coefficient in reaction.products.items():
        if coefficient == 1.0:
            factor = " - "  # flip the signs
            if record_symbolic_operations:
                factor_smp = -1.0
        else:
            factor = f" - {coefficient:f}*"
            if record_symbolic_operations:
                factor_smp = -coefficient

        if symbol in species_info.qssa_species_list:
            i = species_info.ordered_idx_map[symbol] - species_info.n_species
            terms_qss[i] += f"{factor}g_RT_qss[{i}]"
            if record_symbolic_operations:
                factor_smp = syms.convert_symb_to_int(factor_smp)
                terms_qss_smp[i] += factor_smp * syms.g_RT_qss_smp[i]
        else:
            i = species_info.ordered_idx_map[symbol]
            terms[i] += f"{factor}g_RT[{i}]"
            if record_symbolic_operations:
                factor_smp = syms.convert_symb_to_int(factor_smp)
                terms_smp[i] += factor_smp * syms.g_RT_smp[i]

    dg = ""
    if record_symbolic_operations:
        dg_smp = 0
    for i in range(species_info.n_species):
        if terms[i]:
            dg += terms[i]
            if record_symbolic_operations:
                dg_smp += terms_smp[i]
    for i in range(species_info.n_qssa_species):
        if terms_qss[i]:
            dg += terms_qss[i]
            if record_symbolic_operations:
                dg_smp += terms_qss_smp[i]

    if dg[0:3] == " + ":
        # print("p dg = ", dg)
        # print("p dg_smp = ", dg_smp)
        if record_symbolic_operations:
            dg_smp = syms.convert_symb_to_int(dg_smp)
            return dg[3:], dg_smp
        else:
            return dg[3:]
    else:
        # print("m dg = ", dg)
        # print("m dg_smp = ", dg_smp)
        if record_symbolic_operations:
            dg_smp = syms.convert_symb_to_int(dg_smp)
            return "-" + dg[3:], dg_smp
        else:
            return "-" + dg[3:]


def enhancement_d(mechanism, species_info, reaction, syms=None):
    """Write get enhancement."""
    record_symbolic_operations = True
    if syms is None:
        record_symbolic_operations = False

    third_body = reaction.third_body is not None
    falloff = reaction.rate.type == "falloff"
    if not third_body and not falloff:
        raise ValueError("enhancement_d called for a reaction without a third body")

    if not reaction.third_body:
        raise NotImplementedError("FIXME EFFICIENCIES")
        species, coefficient = third_body
        if species == "<mixture>":
            if record_symbolic_operations:
                return "mixture", syms.mixture_smp
            else:
                return "mixture"
        if record_symbolic_operations:
            return (
                f"sc[{species_info.ordered_idx_map[species]}]",
                syms.sc_smp[species_info.ordered_idx_map[species]],
            )
        else:
            return f"sc[{species_info.ordered_idx_map[species]}]"

    efficiencies = reaction.third_body.efficiencies
    alpha = ["mixture"]
    if record_symbolic_operations:
        alpha_smp = [syms.mixture_smp]
    dict_species = {v: i for i, v in enumerate(species_info.all_species_list)}
    sorted_efficiencies = sorted(efficiencies.keys(), key=lambda v: dict_species[v])
    for symbol in sorted_efficiencies:
        efficiency = efficiencies[symbol]
        if symbol not in species_info.qssa_species_list:
            factor = f"( {efficiency:.15g} - 1)"
            if record_symbolic_operations:
                factor_smp = efficiency - 1
            if (efficiency - 1) != 0:
                conc = f"sc[{species_info.ordered_idx_map[symbol]}]"
                if record_symbolic_operations:
                    conc_smp = syms.sc_smp[species_info.ordered_idx_map[symbol]]
                if (efficiency - 1) == 1:
                    alpha.append(f"{conc}")
                    if record_symbolic_operations:
                        alpha_smp.append(conc_smp)
                else:
                    alpha.append(f"{factor}*{conc}")
                    if record_symbolic_operations:
                        factor_smp = syms.convert_symb_to_int(factor_smp)
                        alpha_smp.append(factor_smp * conc_smp)

    if record_symbolic_operations:
        enhancement_smp = 0.0
        for alpha_val in alpha_smp:
            enhancement_smp += alpha_val

    if record_symbolic_operations:
        enhancement_smp = syms.convert_symb_to_int(enhancement_smp)
        return " + ".join(alpha).replace("+ -", "- "), enhancement_smp
    else:
        return " + ".join(alpha).replace("+ -", "- ")


def is_plog(reaction):
    """Return whether the reaction has a PLOG rate, with or without M."""
    return reaction.reaction_type in (
        "pressure-dependent-Arrhenius",
        "three-body-pressure-dependent-Arrhenius",
    )


def plog_terms(reaction, ctuc, aeuc):
    """Return a PLOG rate's pressures (Pa), ascending, with their terms.

    Each pressure has its Arrhenius terms (A in the generated code's units,
    beta, Ea/R in K). Cantera sums the terms given at the same pressure (they may have negative
    A), so a pressure can have several.
    """
    terms = {}
    for pressure, rate in reaction.rate.rates:
        ae = (rate.activation_energy * cc.ureg.joule / cc.ureg.kmol).to(aeuc)
        terms.setdefault(pressure, []).append(
            (
                (rate.pre_exponential_factor * ctuc).to_base_units().m,
                rate.temperature_exponent,
                (1.0 / cc.Rc / cc.ureg.kelvin * ae).m,
            )
        )
    return sorted(terms.items())


def write_plog_rate_function(fstream):
    """Write plog_rate, which evaluates a PLOG rate at the runtime pressure."""
    cw.writer(
        fstream,
        cw.comment(
            "A PLOG rate at ln P: ln k interpolated linearly in ln P between the"
            " tabulated pressures (logp), and the value at the nearer end"
            " outside them, as Cantera's PlogRate; k at a tabulated pressure is"
            " the sum of its Arrhenius terms off[i] to off[i + 1] - 1 (a, b,"
            " ea = Ea/R). Also d ln k/dT at fixed P and d ln k/d ln P, for the"
            " Jacobian."
        ),
    )
    cw.writer(fstream, "template <int NP, int NT>")
    cw.writer(
        fstream,
        "AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real plog_rate("
        "const amrex::Real logP, const amrex::Real logT, const amrex::Real invT,"
        " const amrex::Real (&logp)[NP], const int (&off)[NP + 1],"
        " const amrex::Real (&a)[NT], const amrex::Real (&b)[NT],"
        " const amrex::Real (&ea)[NT], amrex::Real& dlnkdT, amrex::Real& dlnkdlnP)",
    )
    cw.writer(fstream, "{")
    cw.writer(fstream, cw.comment("k and dk/dT at the tabulated pressure i"))
    cw.writer(
        fstream,
        "auto k_at = [&](const int i, amrex::Real& dkdT) {",
    )
    cw.writer(fstream, "amrex::Real k = 0.0;")
    cw.writer(fstream, "dkdT = 0.0;")
    cw.writer(fstream, "for (int t = off[i]; t < off[i + 1]; ++t) {")
    cw.writer(fstream, "const amrex::Real kt = a[t] * exp(b[t] * logT - ea[t] * invT);")
    cw.writer(fstream, "k += kt;")
    cw.writer(fstream, "dkdT += kt * (b[t] + ea[t] * invT) * invT;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "return k;")
    cw.writer(fstream, "};")
    cw.writer(fstream, "amrex::Real dk0dT, dk1dT;")
    cw.writer(fstream, "if (NP == 1 || logP <= logp[0]) {")
    cw.writer(fstream, "const amrex::Real k = k_at(0, dk0dT);")
    cw.writer(fstream, "dlnkdT = dk0dT / k;")
    cw.writer(fstream, "dlnkdlnP = 0.0;")
    cw.writer(fstream, "return k;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "if (logP >= logp[NP - 1]) {")
    cw.writer(fstream, "const amrex::Real k = k_at(NP - 1, dk0dT);")
    cw.writer(fstream, "dlnkdT = dk0dT / k;")
    cw.writer(fstream, "dlnkdlnP = 0.0;")
    cw.writer(fstream, "return k;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "int i = 0;")
    cw.writer(fstream, "while (logP >= logp[i + 1]) {")
    cw.writer(fstream, "++i;")
    cw.writer(fstream, "}")
    cw.writer(fstream, "const amrex::Real k0 = k_at(i, dk0dT);")
    cw.writer(fstream, "const amrex::Real k1 = k_at(i + 1, dk1dT);")
    cw.writer(fstream, "const amrex::Real lnk0 = log(k0);")
    cw.writer(fstream, "const amrex::Real lnk1 = log(k1);")
    cw.writer(fstream, "dlnkdlnP = (lnk1 - lnk0) / (logp[i + 1] - logp[i]);")
    cw.writer(
        fstream, "const amrex::Real f = (logP - logp[i]) / (logp[i + 1] - logp[i]);"
    )
    cw.writer(fstream, "dlnkdT = (1.0 - f) * dk0dT / k0 + f * dk1dT / k1;")
    cw.writer(fstream, "return exp(lnk0 + f * (lnk1 - lnk0));")
    cw.writer(fstream, "}")
    cw.writer(fstream)


def write_log_pressure(fstream, plog_pressure=None):
    """Write logP, the ln of the pressure (Pa) for the PLOG rates.

    The given pressure, or else the ideal-gas pressure of the concentrations
    (mixture, in mol/m^3) and T, so that the rates need nothing from the
    caller: bounded below, so that concentrations of zero (or slightly
    negative, during a solve) give the lowest tabulated pressure rather than
    a NaN.
    """
    if plog_pressure is not None:
        cw.writer(
            fstream,
            cw.comment(f"ln of the pressure for the PLOG rates: {plog_pressure:g} Pa"),
        )
        cw.writer(fstream, f"const amrex::Real logP = {log(plog_pressure):.15g};")
        return
    r_si = cc.R.to(cc.ureg.joule / (cc.ureg.mole / cc.ureg.kelvin)).m
    cw.writer(
        fstream,
        cw.comment("ln of the (ideal-gas) pressure in Pa, for the PLOG rates"),
    )
    cw.writer(
        fstream,
        f"const amrex::Real logP = log(amrex::max(mixture * {r_si:.15g} * T,"
        " amrex::Real(1e-30)));",
    )


def write_plog_rate(fstream, reaction, ctuc, aeuc, k_f="k_f", derivatives=None):
    """Write k_f = plog_rate(...) for a PLOG reaction at the runtime pressure.

    derivatives: the names to store d ln k/dT and d ln k/d ln P in (declared
    by the caller), or None to drop them.
    """
    terms = plog_terms(reaction, ctuc, aeuc)
    flat = [t for _, ts in terms for t in ts]
    offsets = [0]
    for _, ts in terms:
        offsets.append(offsets[-1] + len(ts))

    def join(values):
        return ", ".join(f"{v:.15g}" for v in values)

    cw.writer(fstream, "{")
    cw.writer(
        fstream,
        f"const amrex::Real logp[{len(terms)}] = {{{join(log(p) for p, _ in terms)}}};",
    )
    cw.writer(
        fstream,
        f"const int off[{len(offsets)}] = {{{', '.join(str(o) for o in offsets)}}};",
    )
    for name, column in (("a", 0), ("b", 1), ("ea", 2)):
        cw.writer(
            fstream,
            f"const amrex::Real {name}[{len(flat)}] = {{{join(t[column] for t in flat)}}};",
        )
    if derivatives is None:
        cw.writer(fstream, "amrex::Real dlnkdT_plog, dlnkdlnP_plog;")
        dlnkdt, dlnkdlnp = "dlnkdT_plog", "dlnkdlnP_plog"
    else:
        dlnkdt, dlnkdlnp = derivatives
    cw.writer(
        fstream,
        f"{k_f} = plog_rate(logP, logT, invT, logp, off, a, b, ea, {dlnkdt}, {dlnkdlnp});",
    )
    cw.writer(fstream, "}")
