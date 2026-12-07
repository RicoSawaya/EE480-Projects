# =============================================================================
# EE 480 - PROJECT 1: THE LOW VOLTAGE PROBLEM

# =============================================================================
## Cell 1 - Setup: load the packages
using Pkg
if isfile(joinpath(@__DIR__, "Project.toml"))
# this file sits in a folder with its own pinned package versions: use them
Pkg.activate(@__DIR__)
Pkg.instantiate()
elseif Base.find_package("PowerModels") === nothing || Base.find_package("Ipopt") === nothing
# this file on its own: install the two packages once
Pkg.add("PowerModels")
Pkg.add("Ipopt")
end
## Cell 2 - Load the packages and choose the solver
using PowerModels, Ipopt, LinearAlgebra, Printf
PowerModels.silence() # hide PowerModels' warnings; Cell 3 prints what matters
# Ipopt solves the AC power flow equations. print_level = 0 and sb = "yes" hide its
# banner and iteration log so the classroom output stays readable.
p1_solver = optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0, "sb" => "yes")
# Three small helpers used below
# PowerModels keys every bus/gen/load by a STRING ("1", "2", ...): sort them as numbers
p1_ids(d) = sort(collect(keys(d)), by = k -> parse(Int, k))
# Ipopt reports success as LOCALLY_SOLVED (or ALMOST_LOCALLY_SOLVED / OPTIMAL)
p1_solved(r) = string(r["termination_status"]) in ("LOCALLY_SOLVED", "ALMOST_LOCALLY_SOLVED", "OPTIMAL")
# bus type code -> name (3 = slack, 2 = PV, 1 = PQ)
p1_type(t) = t == 3 ? "slack" : t == 2 ? "PV" : "PQ"
println("PowerModels ", pkgversion(PowerModels), " and Ipopt ", pkgversion(Ipopt), " loaded.")
## Cell 3 - Load the IEEE 14-bus case and look at what is in it
# Use the provided case14.m stored alongside this Julia script.
p1_file = joinpath(@__DIR__, "case14.m")
p1_data = PowerModels.parse_file(p1_file) # what PowerModels solves
p1_raw = PowerModels.parse_file(p1_file; validate = false) # the file as written
# PowerModels works in per unit on baseMVA = 100: pd = 0.478 means 47.8 MW.
# Multiply P and Q by baseMVA to get MW and MVAr.
p1_MVA = p1_data["baseMVA"]
@printf("IEEE 14-bus case (baseMVA = %.0f): %d buses, %d branches, %d gens, %d loads\n",
p1_MVA, length(p1_data["bus"]), length(p1_data["branch"]),
length(p1_data["gen"]), length(p1_data["load"]))
@printf("Total load: %.1f MW, %.1f MVAr\n\n",
p1_MVA * sum(l["pd"] for l in values(p1_data["load"])),
p1_MVA * sum(l["qd"] for l in values(p1_data["load"])))
# Generator data. In PowerModels the voltage setpoint of a PV or slack bus is the
# BUS "vm" value (changing the generator's "vg" alone does nothing in solve_ac_pf).
@printf("%3s %3s %-5s %6s %6s %6s %6s %6s\n",
"Gen", "Bus", "type", "P set", "Pmax", "Qmin", "Qmax", "V set")
@printf("%3s %3s %-5s %6s %6s %6s %6s %6s\n",
"", "", "", "MW", "MW", "MVAr", "MVAr", "p.u.")
for k in p1_ids(p1_data["gen"])
g = p1_data["gen"][k]
b = p1_data["bus"][string(g["gen_bus"])]
# the slack's P is not a setpoint: the power flow solves for it
pset = b["bus_type"] == 3 ? "free" : @sprintf("%.1f", p1_MVA * g["pg"])
@printf("%3s %3d %-5s %6s %6.1f %6.1f %6.1f %6.3f\n", k, g["gen_bus"],
p1_type(b["bus_type"]), pset, p1_MVA * g["pmax"], p1_MVA * g["qmin"],
p1_MVA * g["qmax"], b["vm"])
end
# What PowerModels changed or dropped while reading the file (silenced warnings)
println("\nNotes on the data:")
for k in p1_ids(p1_data["bus"])
t_file, t_pm = p1_raw["bus"][k]["bus_type"], p1_data["bus"][k]["bus_type"]
if t_file != t_pm
@printf(" * Bus %s is type %d (%s) in the file but has a generator,\n",
k, t_file, p1_type(t_file))
@printf(" so PowerModels makes it type %d (%s).\n", t_pm, p1_type(t_pm))
end
end
for k in p1_ids(p1_data["shunt"])
s = p1_data["shunt"][k]
@printf(" * Existing shunt capacitor at Bus %d: bs = %.2f p.u.",
s["shunt_bus"], s["bs"])
@printf(" = %.1f MVAr at 1.0 p.u.\n", p1_MVA * s["bs"])
end
@printf(" * rate_a missing on %d of %d branches: rateA = 0 in the file",
count(!haskey(br, "rate_a") for br in values(p1_data["branch"])),
length(p1_data["branch"]))
println(" means \"no limit\"")
println(" and PowerModels drops it (thermal ratings are not needed in this project).")
if all(b["base_kv"] == 0 for b in values(p1_data["bus"]))
println(" * base_kv = 0 for every bus in the file: voltages are in p.u. only.")
end
## Cell 4 - AC power flow on the original case (for comparison)
p1_res0 = solve_ac_pf(p1_data, p1_solver)
println("Original case: AC power flow status = ", p1_res0["termination_status"])
p1_solved(p1_res0) || error("the power flow did not solve - check the data")
# solution voltages: vm in p.u., va in radians; gen pg/qg in per unit (x 100 for MW/MVAr)
p1_vm0 = Dict(parse(Int, k) => b["vm"] for (k, b) in p1_res0["solution"]["bus"])
p1_vmin0, p1_bmin0 = findmin(p1_vm0) # findmin on a Dict gives (value, key)
@printf(" Lowest voltage: Bus %d = %.4f p.u.\n", p1_bmin0, p1_vmin0)
@printf(" Slack generator (Bus 1): P = %.1f MW, Q = %.1f MVAr\n",
p1_MVA * p1_res0["solution"]["gen"]["1"]["pg"],
p1_MVA * p1_res0["solution"]["gen"]["1"]["qg"])
## Cell 5 - Create the "stressed" case: every load + 40%
p1_stress = 1.40 # load multiplier: 1.40 means +40%
p1_case = deepcopy(p1_data) # deepcopy: the original case stays untouched
for (k, load) in p1_case["load"]
load["pd"] *= p1_stress # real power
load["qd"] *= p1_stress # reactive power, same factor -> constant power factor
end
p1_P0 = p1_MVA * sum(l["pd"] for l in values(p1_data["load"]))
p1_Q0 = p1_MVA * sum(l["qd"] for l in values(p1_data["load"]))
p1_P1 = p1_MVA * sum(l["pd"] for l in values(p1_case["load"]))
p1_Q1 = p1_MVA * sum(l["qd"] for l in values(p1_case["load"]))
@printf("Stressed case: every load x %.2f", p1_stress)
println(" (P and Q, so each load keeps its power factor)")
@printf(" Total load: %.1f MW -> %.1f MW, %.1f MVAr -> %.1f MVAr\n",
p1_P0, p1_P1, p1_Q0, p1_Q1)
println(" Generator P setpoints are unchanged: the slack (Bus 1) must pick up")
@printf(" the extra %.1f MW plus the extra losses.\n", p1_P1 - p1_P0)
## Cell 6 - AC power flow on the stressed case: bus voltages and the lowest bus
p1_res = solve_ac_pf(p1_case, p1_solver)
println("Stressed case: AC power flow status = ", p1_res["termination_status"])
p1_solved(p1_res) || error("the power flow did not solve - check the data")
p1_vm = Dict(parse(Int, k) => b["vm"] for (k, b) in p1_res["solution"]["bus"])
p1_vmin, p1_bmin = findmin(p1_vm)
# (a) original vs stressed voltage for all 14 buses
@printf("\n%3s %-5s %10s %10s %8s\n",
"Bus", "type", "V original", "V stressed", "change")
@printf("%3s %-5s %10s %10s %8s\n", "", "", "p.u.", "p.u.", "p.u.")
for i in sort(collect(keys(p1_vm)))
flag = p1_vm[i] < 0.95 ? " <-- below 0.95" : ""
i == p1_bmin && (flag *= " <-- lowest")
@printf("%3d %-5s %10.4f %10.4f %8.4f%s\n", i,
p1_type(p1_case["bus"][string(i)]["bus_type"]), p1_vm0[i], p1_vm[i],
p1_vm[i] - p1_vm0[i], flag)
end
# (b) the lowest-voltage bus
p1_lowbuses = sort([i for (i, v) in p1_vm if v < 0.95])
@printf("\nLowest voltage in the stressed case: Bus %d = %.4f p.u.\n", p1_bmin,
p1_vmin)
println("Buses below 0.95 p.u.: ",
isempty(p1_lowbuses) ? "none" : join(p1_lowbuses, ", "))
## Cell 7 - Generators in the stressed case: are they inside their limits?
# IMPORTANT: solve_ac_pf holds every PV bus at its voltage setpoint and does NOT
# enforce the generators' reactive limits (Qmin/Qmax): Q goes wherever it must.
# The slack (Bus 1) supplies whatever P and Q are still missing, also unlimited.
# (The slack's 0..10 MVAr range in case14.m comes from the file's data conversion -
# see the warnings at the end of case14.m - so it is usually not taken literally.)
@printf("%3s %3s %-5s %6s %6s %6s %6s %6s\n",
"Gen", "Bus", "type", "P", "Pmax", "Q", "Qmin", "Qmax")
@printf("%3s %3s %-5s %6s %6s %6s %6s %6s\n",
"", "", "", "MW", "MW", "MVAr", "MVAr", "MVAr")
p1_out_pv, p1_out_slack = Int[], Int[] # buses whose generator is outside its Q range
for k in p1_ids(p1_case["gen"])
g = p1_case["gen"][k]
s = p1_res["solution"]["gen"][k]
btype = p1_type(p1_case["bus"][string(g["gen_bus"])]["bus_type"])
P, Q = p1_MVA * s["pg"], p1_MVA * s["qg"] # per unit -> MW, MVAr
Pmax, Qmin, Qmax = p1_MVA * g["pmax"], p1_MVA * g["qmin"], p1_MVA * g["qmax"]
flags = String[]
P > Pmax + 0.05 && push!(flags, "P above Pmax")
Q > Qmax + 0.05 && push!(flags, "Q above Qmax")
Q < Qmin - 0.05 && push!(flags, "Q below Qmin")
if Q > Qmax + 0.05 || Q < Qmin - 0.05
push!(btype == "slack" ? p1_out_slack : p1_out_pv, g["gen_bus"])
end
flag = isempty(flags) ? "" : " <-- " * join(flags, ", ")
@printf("%3s %3d %-5s %6.1f %6.1f %6.1f %6.1f %6.1f%s\n",
k, g["gen_bus"], btype, P, Pmax, Q, Qmin, Qmax, flag)
end
println("\nGenerators outside their reactive limits: PV buses ",
isempty(p1_out_pv) ? "none" : join(p1_out_pv, ", "), "; slack bus ",
isempty(p1_out_slack) ? "none" : join(p1_out_slack, ", "))
println("solve_ac_pf did not stop them: it does not enforce Qmin/Qmax.")

# =============================================================================
# INSTALLMENT 2
# =============================================================================

## Cell 8 - Respect reactive limits of PV generators and re-solve

# The first stressed power flow may demand more Q than a PV generator can supply.
# If so, hold its Q at the nearest bound and let its voltage float (PV -> PQ).
# This follows the instructor's suggested approach:
#  - turn that generator off in the model;
#  - replace its fixed P and Q contribution with an equivalent negative load;
#  - change the bus to PQ; and
#  - re-run AC power flow, repeating if new PV generators reach their limits.
# The slack generator remains unconstrained in this simplified analysis.

p2_case = deepcopy(p1_case)
p2_res = p1_res
p2_converted = Int[]

for iteration in 1:(length(p2_case["gen"]) + 1)
    new_conversions = Int[]

    for k in p1_ids(p2_case["gen"])
        g = p2_case["gen"][k]

        # Skip generators already converted in a previous iteration.
        get(g, "gen_status", 1) == 1 || continue

        busnum = g["gen_bus"]
        busdata = p2_case["bus"][string(busnum)]

        # Do not convert the reference/slack generator.
        busdata["bus_type"] == 3 && continue

        # Q is in per unit in the PowerModels data and solution.
        Qcalc = p2_res["solution"]["gen"][k]["qg"]
        Qlimit = clamp(Qcalc, g["qmin"], g["qmax"])
        abs(Qcalc - Qlimit) < 1.0e-6 && continue

        # Generator with fixed P and fixed Q can be represented as a
        # negative PQ load at its bus (the injection is -load).
        load_id = maximum(parse(Int, key) for key in keys(p2_case["load"])) + 1
        p2_case["load"][string(load_id)] = Dict{String,Any}(
            "index" => load_id,
            "load_bus" => busnum,
            "pd" => -g["pg"],
            "qd" => -Qlimit,
            "status" => 1,
            "source_id" => ["load", load_id]
        )

        # Remove the PV generator's voltage-control action.
        g["gen_status"] = 0
        busdata["bus_type"] = 1

        push!(new_conversions, busnum)
        @printf("Iteration %d: Bus %d exceeded Q limit (%.2f MVAr). Fixed Q = %.2f MVAr; PV -> PQ\n",
                iteration, busnum, Qcalc * p1_MVA, Qlimit * p1_MVA)
    end

    if isempty(new_conversions)
        println("Reactive-limit iteration complete. No remaining PV Q violations.")
        break
    end

    append!(p2_converted, new_conversions)

    # Re-solve with the Q-limited generators represented as fixed injections.
    global p2_res = solve_ac_pf(p2_case, p1_solver)
    println("Q-limited power flow status = ", p2_res["termination_status"])
    p1_solved(p2_res) || error("Q-limited AC power flow did not converge")
end

println("PV buses converted to PQ: ",
        isempty(p2_converted) ? "none" : join(sort(unique(p2_converted)), ", "))
println("Note: Bus 1's slack generator reactive limit is NOT enforced here.")


## Cell 9 - Voltage table for ALL 14 buses after enforcing PV Q limits

p2_vm = Dict(parse(Int, k) => b["vm"]
             for (k, b) in p2_res["solution"]["bus"])
p2_vmin, p2_problem_bus = findmin(p2_vm)
p2_below = sort([i for (i, v) in p2_vm if v < 0.95])

println("\nINSTALLMENT 2 -- ALL BUS VOLTAGES")
@printf("%3s %-5s %12s %12s %12s %s\n",
        "Bus", "type", "Original", "Stressed", "Q-limited", "Status")
@printf("%3s %-5s %12s %12s %12s %s\n",
        "", "", "(p.u.)", "(p.u.)", "(p.u.)", "")

for i in sort(collect(keys(p2_vm)))
    flag = p2_vm[i] < 0.95 ? "BELOW 0.95" : "OK"
    i == p2_problem_bus && (flag *= " <-- LOWEST")
    @printf("%3d %-5s %12.5f %12.5f %12.5f %s\n",
            i,
            p1_type(p2_case["bus"][string(i)]["bus_type"]),
            p1_vm0[i], p1_vm[i], p2_vm[i], flag)
end

@printf("\nLowest Q-limited voltage: Bus %d = %.5f p.u.\n",
        p2_problem_bus, p2_vmin)
println("Buses below 0.95 p.u.: ",
        isempty(p2_below) ? "none" : join(p2_below, ", "))

# Optional: save the voltage table for use in a report.
p2_csv = joinpath(@__DIR__, "Installment2_bus_voltages.csv")
open(p2_csv, "w") do io
    println(io, "bus,original_pu,stressed_unlimited_Q_pu,stressed_Q_limited_pu,below_0_95")
    for i in sort(collect(keys(p2_vm)))
        println(io, join((i, round(p1_vm0[i]; digits=7),
                           round(p1_vm[i]; digits=7),
                           round(p2_vm[i]; digits=7), p2_vm[i] < 0.95), ","))
    end
end
println("Voltage table saved to: ", p2_csv)


## Cell 10 - Quantify Q needed to hold the problem bus at 0.95 p.u.

# Define the deficit precisely: extra local reactive power injection (MVAr)
# needed to raise the weakest bus to exactly 0.95 p.u., while keeping
# the other operating assumptions fixed.
# This is NOT the final capacitor rating (Installment 3).

if p2_vmin >= 0.95
    println("\nAll buses are already at or above 0.95 p.u.")
    println("Minimum extra Q injection under this definition = 0.0 MVAr.")
else
    p2_test = deepcopy(p2_case)
    p2_bus_key = string(p2_problem_bus)

    # Create a fictitious synchronous condenser
    # (generator with P = 0 and a wide reactive power capability range).
    p2_test["bus"][p2_bus_key]["bus_type"] == 1 ||
        error("The problem bus is not PQ; inspect the generator model before proceeding")

    gen_id = maximum(parse(Int, k) for k in keys(p2_test["gen"])) + 1
    condenser = deepcopy(p2_test["gen"]["1"])
    condenser["index"] = gen_id
    condenser["source_id"] = ["gen", gen_id]
    condenser["gen_bus"] = p2_problem_bus
    condenser["gen_status"] = 1
    condenser["pg"] = 0.0
    condenser["qg"] = 0.0
    condenser["pmin"] = 0.0
    condenser["pmax"] = 0.0
    condenser["qmin"] = -10.0  # per unit = -1000 MVAr at 100 MVA
    condenser["qmax"] = 10.0   # per unit = +1000 MVAr at 100 MVA
    condenser["vg"] = 0.95
    p2_test["gen"][string(gen_id)] = condenser

    # PowerModels solve_ac_pf uses the BUS voltage setpoint for PV buses.
    p2_test["bus"][p2_bus_key]["bus_type"] = 2
    p2_test["bus"][p2_bus_key]["vm"] = 0.95

    p2_target_res = solve_ac_pf(p2_test, p1_solver)
    println("\n0.95-p.u. target power flow status = ",
            p2_target_res["termination_status"])
    p1_solved(p2_target_res) || error("Target-voltage power flow did not converge")

    p2_Q_deficit = p1_MVA * p2_target_res["solution"]["gen"][string(gen_id)]["qg"]
    p2_target_vm = p2_target_res["solution"]["bus"][p2_bus_key]["vm"]

    @printf("Problem bus: Bus %d\n", p2_problem_bus)
    @printf("Voltage before local Q support: %.5f p.u.\n", p2_vmin)
    @printf("Target voltage: %.5f p.u.\n", p2_target_vm)
    @printf("Extra reactive power injection required: %.4f MVAr\n", p2_Q_deficit)

    if p2_Q_deficit < 0
        println("Negative Q indicates reactive power absorption rather than injection.")
    end
    println("This is a local target-voltage Q requirement, NOT final capacitor sizing.")
    println("The other bus voltages and remaining operating limits need checking")
    println("when choosing a physical capacitor in Installment 3.")
end

# End of Installment 2.  The baseline and stressed 40% load cases are unchanged.

## Cell 11 - Add a new capacitor shunt and test several bs values

# Keep the Q-limited, +40% stressed case from Installment 2 as our BEFORE case.
# Bus 14 was the lowest-voltage bus in that case (p2_problem_bus).
# Positive bs is a capacitor; its injection varies with the square of voltage.
# bs is per-unit susceptance. At 100 MVA base, bs = 0.0020 means
# 0.0020 * 100 = 0.200 MVAr = 200 kVAr at 1.00 p.u. voltage.

p3_problem_bus = p2_problem_bus
p3_voltage_limit = 0.95
p3_buffered_limit = 0.95020  # slight planning buffer above the strict > 0.95 requirement

function p3_make_capacitor_case(bs)
    case = deepcopy(p2_case)
    id = maximum(parse(Int, key) for key in keys(case["shunt"])) + 1
    case["shunt"][string(id)] = Dict{String,Any}(
        "index" => id,
        "source_id" => ["shunt", id],
        "shunt_bus" => p3_problem_bus,
        "gs" => 0.0,
        "bs" => bs,
        "status" => 1
    )
    return case
end

# Compare a range of capacitor ratings. Trial ratings at 1.0 p.u.
# are bs * p1_MVA MVAr, or bs * p1_MVA * 1000 kVAr.
p3_bs_trials = [0.0005, 0.0010, 0.0012, 0.0013, 0.00134,
                0.0015, 0.0020, 0.0030, 0.0050]
p3_trials = NamedTuple[]

println("\nINSTALLMENT 3 -- SHUNT CAPACITOR TRIALS AT BUS ", p3_problem_bus)
@printf("%9s %13s %12s %12s %9s %12s\n",
        "bs (p.u.)", "Rating (kVAr)", "Lowest Bus", "Lowest V", "> 0.95?", "Buffer met?")

for bs in p3_bs_trials
    test_case = p3_make_capacitor_case(bs)
    test_result = solve_ac_pf(test_case, p1_solver)

    if !p1_solved(test_result)
        @printf("%9.5f %13.1f %12s %12s %9s %12s\n",
                bs, bs * p1_MVA * 1000, "--", "--", "FAILED", "--")
        push!(p3_trials, (bs=bs, rating_kvar=bs * p1_MVA * 1000,
                          minbus=0, minv=NaN, passes=false, buffer_ok=false))
        continue
    end

    vm = Dict(parse(Int, k) => b["vm"] for (k, b) in test_result["solution"]["bus"])
    minv, minbus = findmin(vm)
    passes = all(v > p3_voltage_limit for v in values(vm))
    buffer_ok = all(v >= p3_buffered_limit for v in values(vm))
    push!(p3_trials, (bs=bs, rating_kvar=bs * p1_MVA * 1000,
                      minbus=minbus, minv=minv, passes=passes, buffer_ok=buffer_ok))
    @printf("%9.5f %13.1f %12d %12.6f %9s %12s\n",
            bs, bs * p1_MVA * 1000, minbus, minv,
            passes ? "YES" : "NO", buffer_ok ? "YES" : "NO")
end

# Save EVERY trial as evidence that several bs values were investigated.
p3_trial_csv = joinpath(@__DIR__, "Installment3_Capacitor_Trials.csv")
open(p3_trial_csv, "w") do io
    println(io, "bs_pu,rating_kvar,min_voltage_bus,min_voltage_pu,all_above_0_95,buffer_met")
    for trial in p3_trials
        println(io, join((trial.bs, trial.rating_kvar, trial.minbus,
                          trial.minv, trial.passes, trial.buffer_ok), ","))
    end
end
println("Capacitor trial table saved to: ", p3_trial_csv)


## Cell 12 - Select a practical trial and print the final before/after table

# Select the smallest tested size satisfying the small planning buffer.
# If no trial meets that extra buffer, stop rather than claiming success.
p3_valid_trials = [trial for trial in p3_trials if trial.buffer_ok]
isempty(p3_valid_trials) && error("No tested shunt bs achieved the voltage buffer; expand p3_bs_trials")
p3_selected = first(p3_valid_trials)
p3_bs = p3_selected.bs

p3_case = p3_make_capacitor_case(p3_bs)
p3_res = solve_ac_pf(p3_case, p1_solver)
p1_solved(p3_res) || error("Final capacitor-case power flow did not converge")
p3_vm = Dict(parse(Int, k) => b["vm"] for (k, b) in p3_res["solution"]["bus"])
p3_minv, p3_minbus = findmin(p3_vm)
p3_below = sort([i for (i, v) in p3_vm if v <= p3_voltage_limit])

@printf("\nCHOSEN CAPACITOR: Bus %d, bs = %.5f p.u., rated %.1f kVAr at 1.0 p.u.\n",
        p3_problem_bus, p3_bs, p3_bs * p1_MVA * 1000)
@printf("Actual Q injection at Bus %d (at %.5f p.u.): %.4f MVAr\n",
        p3_problem_bus, p3_vm[p3_problem_bus],
        p3_bs * p1_MVA * p3_vm[p3_problem_bus]^2)

println("\nINSTALLMENT 3 -- BEFORE AND AFTER VOLTAGE TABLE")
@printf("%4s %14s %14s %13s %14s\n",
        "Bus", "Before (p.u.)", "After (p.u.)", "Change (p.u.)", "Status")
for i in sort(collect(keys(p3_vm)))
    status = p3_vm[i] > p3_voltage_limit ? "OK" : "BELOW/AT 0.95"
    @printf("%4d %14.6f %14.6f %+13.6f %14s\n",
            i, p2_vm[i], p3_vm[i], p3_vm[i] - p2_vm[i], status)
end
@printf("Before: lowest voltage = %.6f p.u. at Bus %d\n", p2_vmin, p2_problem_bus)
@printf("After:  lowest voltage = %.6f p.u. at Bus %d\n", p3_minv, p3_minbus)
println("Buses at or below 0.95 p.u. after capacitor: ",
        isempty(p3_below) ? "NONE" : join(p3_below, ", "))

p3_voltage_csv = joinpath(@__DIR__, "Installment3_Before_After_Voltages.csv")
open(p3_voltage_csv, "w") do io
    println(io, "bus,before_Q_limited_pu,after_capacitor_pu,change_pu,below_or_equal_0_95")
    for i in sort(collect(keys(p3_vm)))
        println(io, join((i,
            round(p2_vm[i]; digits=8), round(p3_vm[i]; digits=8),
            round(p3_vm[i] - p2_vm[i]; digits=8), p3_vm[i] <= p3_voltage_limit), ","))
    end
end
println("Before/after voltage CSV saved to: ", p3_voltage_csv)

# Note: Slack Bus 1 remains unconstrained in this simplified model.
p3_slack_P = p1_MVA * p3_res["solution"]["gen"]["1"]["pg"]
p3_slack_Pmax = p1_MVA * p3_case["gen"]["1"]["pmax"]
@printf("Slack Bus 1 real power after compensation: %.2f MW (Pmax = %.2f MW)\n",
        p3_slack_P, p3_slack_Pmax)
if p3_slack_P > p3_slack_Pmax
    println("LIMITATION: Slack Bus 1 still exceeds Pmax; capacitor alone does not fix dispatch.")
end


## Cell 13 - Generate a before/after SVG voltage profile (no extra packages)

# SVG is a vector figure that can be inserted into Word or converted to PNG.
# Everything is drawn from the ACTUAL Julia results, not assumed numbers.
p3_plot_file = joinpath(@__DIR__, "Installment3_Voltage_Profile.svg")
p3_x(i) = 72.0 + (i - 1) * 62.0
p3_y(v) = 426.0 - (v - 0.94) * 2800.0

open(p3_plot_file, "w") do io
    println(io, "<svg xmlns='http://www.w3.org/2000/svg' width='990' height='520' viewBox='0 0 990 520'>")
    println(io, "<rect width='990' height='520' fill='white'/>")
    println(io, "<text x='495' y='30' text-anchor='middle' font-family='Arial' font-size='21' font-weight='bold'>IEEE 14-Bus Voltage Profile: Before vs. After Capacitor</text>")
    for tick in 0.94:0.02:1.06
        y = p3_y(tick)
        @printf(io, "<line x1='65' y1='%.2f' x2='885' y2='%.2f' stroke='#dedede'/>\n", y, y)
        @printf(io, "<text x='55' y='%.2f' text-anchor='end' font-family='Arial' font-size='12'>%.2f</text>\n", y + 4, tick)
    end
    @printf(io, "<line x1='65' y1='%.2f' x2='885' y2='%.2f' stroke='#c43a35' stroke-width='2' stroke-dasharray='7,6'/>\n",
            p3_y(p3_voltage_limit), p3_y(p3_voltage_limit))
    for i in 1:14
        @printf(io, "<text x='%.2f' y='454' text-anchor='middle' font-family='Arial' font-size='12'>%d</text>\n", p3_x(i), i)
    end
    before_points = join([@sprintf("%.2f,%.2f", p3_x(i), p3_y(p2_vm[i])) for i in 1:14], " ")
    after_points = join([@sprintf("%.2f,%.2f", p3_x(i), p3_y(p3_vm[i])) for i in 1:14], " ")
    println(io, "<polyline points='", before_points,
        "' fill='none' stroke='#2563eb' stroke-width='5' stroke-dasharray='7,6'/>")

# After capacitor: thinner green line
println(io, "<polyline points='", after_points,
        "' fill='none' stroke='#16816c' stroke-width='2'/>")

# Different marker sizes to make both results visible
for i in 1:14
    @printf(io, "<circle cx='%.2f' cy='%.2f' r='6' fill='#2563eb'/>\n",
            p3_x(i), p3_y(p2_vm[i]))

    @printf(io, "<circle cx='%.2f' cy='%.2f' r='2.5' fill='#16816c'/>\n",
            p3_x(i), p3_y(p3_vm[i]))
end
    println(io, "<polyline points='", after_points, "' fill='none' stroke='#16816c' stroke-width='2.8' stroke-linejoin='round'/>")
    for i in 1:14
        @printf(io, "<circle cx='%.2f' cy='%.2f' r='3.3' fill='#446aa1'/>\n", p3_x(i), p3_y(p2_vm[i]))
        @printf(io, "<circle cx='%.2f' cy='%.2f' r='3.3' fill='#16816c'/>\n", p3_x(i), p3_y(p3_vm[i]))
    end
    println(io, "<text x='470' y='485' text-anchor='middle' font-family='Arial' font-size='14'>Bus Number</text>")
    println(io, "<text x='20' y='245' transform='rotate(-90,20,245)' text-anchor='middle' font-family='Arial' font-size='14'>Voltage (p.u.)</text>")
    println(io, "<line x1='600' y1='65' x2='635' y2='65' stroke='#446aa1' stroke-width='3'/>")
    println(io, "<text x='641' y='70' font-family='Arial' font-size='13'>Before capacitor</text>")
    println(io, "<line x1='600' y1='87' x2='635' y2='87' stroke='#16816c' stroke-width='3'/>")
    println(io, "<text x='641' y='92' font-family='Arial' font-size='13'>After capacitor</text>")
    println(io, "<line x1='600' y1='109' x2='635' y2='109' stroke='#c43a35' stroke-width='2' stroke-dasharray='7,6'/>")
    println(io, "<text x='641' y='114' font-family='Arial' font-size='13'>0.95 p.u. minimum</text>")
    println(io, "</svg>")
end
println("Voltage profile graph saved to: ", p3_plot_file)
println("END OF INSTALLMENT 3 -- verify all values before preparing the final report.")