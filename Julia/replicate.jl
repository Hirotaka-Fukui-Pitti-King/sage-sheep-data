# Fresh computations only. Dispatch to the original model and reviewed NUTS.
include(joinpath(@__DIR__, "run_final_soe_reviewed.jl"))

function replicate_main(args)
    isempty(args) && error("A replication action is required")
    action = first(args)
    if action == "preflight"
        # Start from the independently verified calibration and data snapshots.
        soe_run(SOE_CODES; dynamic=true, reference=true)
        soe_preflight()
        iv_prior_table()
        ctxs = iv_contexts()
        iv_selftest(ctxs)
    elseif action == "prior"
        length(args) == 3 || error("prior ISO S1|S2")
        co, sp = args[2:3]
        ctx = iv_contexts(write_sample=false)[co]
        iv_prior_predictive(ctx, sp; allow_review=(co == "ZAF"))
        nvr_prior_review(nv_context(ctx, sp; write_checks=false))
    elseif action == "probe"
        length(args) == 4 || error("probe ISO SPEC serial|parallel")
        iv_probe(iv_contexts(write_sample=false)[args[2]], args[3], args[4])
    elseif action == "compare-probes"
        iv_compare_probes(iv_contexts(write_sample=false))
    elseif action == "map"
        length(args) == 3 || error("map ISO SPEC")
        iv_main(["--mode", args[2], "--spec", args[3]])
    elseif action in ("ad-check", "isolation-check", "smoke", "pilot")
        length(args) == 3 || error("action ISO SPEC")
        nv_main(["--" * action, args[2], "--spec", args[3]])
    elseif action in ("review-zaf", "pilot-quantitative", "readiness", "production", "quantitative")
        length(args) == 3 || error("action ISO SPEC")
        nvr_main(["--" * action, args[2], "--spec", args[3]])
    else
        error("Unknown replication action ", action)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    replicate_main(ARGS)
end
