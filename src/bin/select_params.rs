use clap::Parser;
use serde::Serialize;
use std::fs;

const MAX_NU: usize = 250;
const MAX_GAMMA: usize = 128;

#[derive(Parser, Debug)]
#[command(author, version, about = "Select circuit parameters from epsilon, delta, sensitivity, c, N, d")]
struct Args {
    /// Epsilon dagger (> 0)
    #[arg(long)]
    epsilon: f64,

    /// Delta dagger (> 0)
    #[arg(long)]
    delta: f64,

    /// Sensitivity Delta (positive integer)
    #[arg(long, default_value_t = 1)]
    sensitivity: usize,

    /// Quantization precision factor c in |a_i(p_hat_i) - a_i(p_i^*)| <= c * epsilon / Delta
    #[arg(long)]
    c: f64,

    /// Number of output blocks
    #[arg(long)]
    d: usize,

    /// Matrix row count (called n in params file)
    #[arg(long)]
    n: usize,

    /// Optional output path. If omitted, prints TOML to stdout.
    #[arg(long)]
    out: Option<String>,

    /// Print machine-readable benchmark key/value lines.
    #[arg(long, default_value_t = false)]
    benchmark_output: bool,

    /// Disable the terminating-level lookahead and use the original greedy rule (minimal nu
    /// with tau = round(2^nu p*) at every level), e.g. to reproduce earlier parameter sets.
    #[arg(long, default_value_t = false)]
    no_lookahead: bool,

    /// Disable the search over earlier levels (keep only the terminating-level lookahead).
    #[arg(long, default_value_t = false)]
    no_search: bool,
}

#[derive(Serialize)]
struct OutputParams {
    d: usize,
    n: usize,
    sensitivity: usize,
    nu_i: Vec<usize>,
    tau_i: Vec<u64>,
}

fn sigmoid(t: f64) -> f64 {
    1.0 / (1.0 + (-t).exp())
}

fn logit(p: f64) -> Result<f64, String> {
    if !(p.is_finite() && p > 0.0 && p < 1.0) {
        return Err(format!("logit requires p in (0,1), got {p}"));
    }
    Ok((p / (1.0 - p)).ln())
}

fn quantize(p: f64, nu: usize) -> Result<(u64, f64), String> {
    if !(p.is_finite() && p > 0.0 && p < 1.0) {
        return Err(format!("probability must be finite and in (0,1), got {p}"));
    }
    if nu > MAX_NU {
        return Err(format!("nu must be <= {MAX_NU}, got {nu}"));
    }

    let two_pow_nu = 2f64.powi(nu as i32);
    let tau_f = (two_pow_nu * p).round();
    if !(tau_f.is_finite() && tau_f >= 0.0 && tau_f <= (u64::MAX as f64)) {
        return Err(format!("quantized tau out of u64 range for nu={nu}, p={p}"));
    }

    let tau = tau_f as u64;
    let p_hat = (tau as f64) / two_pow_nu;
    Ok((tau, p_hat))
}

fn ceil_log2_u64(x: u64) -> u32 {
    if x <= 1 {
        0
    } else {
        64 - (x - 1).leading_zeros()
    }
}

fn select_nu_and_tau_for_ai(
    p_star: f64,
    prefix_logit: f64,
    max_ai_error: f64,
) -> Result<(usize, u64, f64), String> {
    if !(max_ai_error.is_finite() && max_ai_error > 0.0) {
        return Err(format!(
            "max ai error must be finite and > 0, got {max_ai_error}"
        ));
    }

    let a_star = -logit(p_star)? + prefix_logit;

    for nu in 0..=MAX_NU {
        let (tau, p_hat) = quantize(p_star, nu)?;
        // Keep p_hat strictly in (0,1) so logit is well-defined.
        if !(p_hat > 0.0 && p_hat < 1.0) {
            continue;
        }

        let a_hat = -logit(p_hat)? + prefix_logit;
        let ai_error = (a_hat - a_star).abs();
        if ai_error <= max_ai_error {
            return Ok((nu, tau, p_hat));
        }
    }

    Err(format!(
        "could not find nu <= {MAX_NU} satisfying ai quantization criterion for p*={p_star}"
    ))
}

/// Extra precision bits considered beyond the minimal nu when looking for a cheaper
/// terminating quantization.
const LOOKAHEAD_EXTRA_BITS: usize = 32;

#[derive(Clone, Copy, Debug)]
struct Choice {
    nu: usize,
    tau: u64,
    p_hat: f64,
}

/// All quantizations (nu, tau) of p* with nu in [nu_min, nu_min + extra] and
/// tau in {floor, ceil}(2^nu p*) that satisfy the same privacy tolerance
/// |a_i(p_hat) - a_i(p*)| <= max_ai_error as the minimal choice.
fn tolerant_candidates(
    p_star: f64,
    prefix_logit: f64,
    max_ai_error: f64,
    nu_min: usize,
) -> Result<Vec<Choice>, String> {
    let a_star = -logit(p_star)? + prefix_logit;
    let mut out = Vec::new();
    for nu in nu_min..=(nu_min + LOOKAHEAD_EXTRA_BITS).min(MAX_NU) {
        let two_pow_nu = 2f64.powi(nu as i32);
        let scaled = two_pow_nu * p_star;
        for tau_f in [scaled.floor(), scaled.ceil()] {
            if !(tau_f >= 1.0 && tau_f < two_pow_nu && tau_f <= u64::MAX as f64) {
                continue;
            }
            let tau = tau_f as u64;
            let p_hat = tau as f64 / two_pow_nu;
            if !(p_hat > 0.0 && p_hat < 1.0) {
                continue;
            }
            if (-logit(p_hat)? + prefix_logit - a_star).abs() <= max_ai_error {
                out.push(Choice { nu, tau, p_hat });
            }
        }
    }
    Ok(out)
}

struct PlanCtx {
    eps_over_sensitivity: f64,
    max_ai_error: f64,
    ceil_log2_delta: usize,
    delta: f64,
    lookahead: bool,
    search: bool,
}

/// Extra precision bits, beyond the minimal nu, tried at levels that do not terminate.
const SEARCH_EXTRA_BITS: usize = 3;

/// Branch only once the tail product is within 2^SEARCH_WINDOW_BITS of delta (the levels that
/// decide termination); earlier levels keep the original minimal choice.
const SEARCH_WINDOW_BITS: usize = 48;

/// Upper bound on search nodes (keeps the search fast at small eps / Delta, where many levels
/// fall inside the window). The search is anytime: the best plan found so far is returned, and
/// it never costs more than the greedy plan.
const SEARCH_NODE_BUDGET: usize = 200_000;

/// Algorithm 2 as a search over tolerant quantizations. At every level, with prefix log-odds
/// `prefix_logit` and tail product `tail` = prod_{ceil(log2 Delta) <= j < level} p_hat_j, every
/// candidate satisfies the original tolerance |a_i(p_hat) - a_i(p*)| <= xi / Delta, where p* is
/// computed from the actual prefix (as in the original rule):
///   * a level may terminate if the tail product becomes <= delta (up to LOOKAHEAD_EXTRA_BITS
///     extra bits, floor or ceil);
///   * otherwise it continues with up to SEARCH_EXTRA_BITS extra bits (floor or ceil).
/// Branch and bound returns a sequence minimizing sum_i nu_i (coins per side). The original
/// greedy sequence is one of the candidates, so the result never costs more. Every level
/// satisfies the same tolerance, so Theorem 4.1 applies unchanged, and termination still
/// guarantees delta_hat <= delta.
fn search(
    ctx: &PlanCtx,
    level: usize,
    prefix_logit: f64,
    tail: f64,
    cost: usize,
    path: &mut Vec<Choice>,
    best: &mut Option<(usize, Vec<Choice>)>,
    nodes: &mut usize,
) -> Result<(), String> {
    *nodes += 1;
    if level >= MAX_GAMMA || *nodes > SEARCH_NODE_BUDGET {
        return Ok(());
    }
    let p_star = sigmoid(prefix_logit - ctx.eps_over_sensitivity);
    let (nu_min, _, _) = select_nu_and_tau_for_ai(p_star, prefix_logit, ctx.max_ai_error)?;
    // Admissible bound: the remaining levels must bring the tail product from `tail` down to
    // delta, and a counted level with p_hat = tau / 2^nu (tau >= 1) costs nu >= log2(1 / p_hat).
    let remaining = |tail: f64| (tail / ctx.delta).log2().max(0.0).ceil() as usize;
    if best.as_ref().map_or(false, |(b, _)| cost + nu_min.max(remaining(tail)) >= *b) {
        return Ok(());
    }
    let counts = level >= ctx.ceil_log2_delta;
    let mut candidates = if !counts || remaining(tail) > SEARCH_WINDOW_BITS {
        let (nu, tau, p_hat) = select_nu_and_tau_for_ai(p_star, prefix_logit, ctx.max_ai_error)?;
        vec![Choice { nu, tau, p_hat }]
    } else {
        tolerant_candidates(p_star, prefix_logit, ctx.max_ai_error, nu_min)?
    };
    // Cheapest first, so good bounds are found early.
    candidates.sort_by(|a, b| a.nu.cmp(&b.nu).then(b.p_hat.partial_cmp(&a.p_hat).unwrap()));
    for c in candidates {
        let next_cost = cost + c.nu;
        if best.as_ref().map_or(false, |(b, _)| next_cost >= *b) {
            break;
        }
        let next_tail = if counts { tail * c.p_hat } else { tail };
        if best.as_ref().map_or(false, |(b, _)| next_cost + remaining(next_tail) >= *b) {
            continue;
        }
        path.push(c);
        if counts && next_tail <= ctx.delta {
            *best = Some((next_cost, path.clone()));
        } else if c.nu <= nu_min + SEARCH_EXTRA_BITS {
            search(ctx, level + 1, prefix_logit + logit(c.p_hat)?, next_tail, next_cost, path, best, nodes)?;
        }
        path.pop();
    }
    Ok(())
}

/// The original Algorithm 2 (greedy minimal nu at every level), with the terminating-level
/// lookahead of [`tolerant_candidates`] if `ctx.lookahead`.
fn greedy(ctx: &PlanCtx, level: usize, prefix_logit: f64, tail: f64) -> Result<(usize, Vec<Choice>), String> {
    if level >= MAX_GAMMA {
        return Err(format!("did not satisfy stopping criterion within gamma <= {MAX_GAMMA}"));
    }
    let p_star = sigmoid(prefix_logit - ctx.eps_over_sensitivity);
    let (nu, tau, p_hat) = select_nu_and_tau_for_ai(p_star, prefix_logit, ctx.max_ai_error)?;
    let default = Choice { nu, tau, p_hat };
    let counts = level >= ctx.ceil_log2_delta;
    let next_tail = |c: &Choice| if counts { tail * c.p_hat } else { tail };

    if counts && next_tail(&default) <= ctx.delta {
        return Ok((default.nu, vec![default]));
    }

    let mut best_terminating: Option<Choice> = None;
    if ctx.lookahead && counts {
        for c in tolerant_candidates(p_star, prefix_logit, ctx.max_ai_error, default.nu)? {
            if next_tail(&c) <= ctx.delta
                && best_terminating.map_or(true, |b| c.nu < b.nu || (c.nu == b.nu && c.p_hat > b.p_hat))
            {
                best_terminating = Some(c);
            }
        }
    }

    let (rest_cost, rest) = greedy(ctx, level + 1, prefix_logit + logit(default.p_hat)?, next_tail(&default))?;
    let cost_continue = default.nu + rest_cost;

    match best_terminating {
        Some(c) if c.nu <= cost_continue => Ok((c.nu, vec![c])),
        _ => {
            let mut seq = vec![default];
            seq.extend(rest);
            Ok((cost_continue, seq))
        }
    }
}

fn plan(ctx: &PlanCtx) -> Result<Vec<Choice>, String> {
    let mut best = Some(greedy(ctx, 0, 0.0, 1.0)?);
    if ctx.search {
        search(ctx, 0, 0.0, 1.0, 0, &mut Vec::new(), &mut best, &mut 0)?;
    }
    Ok(best.unwrap().1)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();

    if !(args.epsilon.is_finite() && args.epsilon > 0.0) {
        return Err("epsilon must be a finite positive number".into());
    }
    if !(args.delta.is_finite() && args.delta > 0.0) {
        return Err("delta must be a finite positive number".into());
    }
    if args.sensitivity == 0 {
        return Err("sensitivity must be >= 1".into());
    }
    if !(args.c.is_finite() && args.c > 0.0 && args.c < 1.0) {
        return Err("c must be a finite number in (0,1)".into());
    }

    let sensitivity_f = args.sensitivity as f64;
    let eps_over_sensitivity = args.epsilon / sensitivity_f;
    let max_ai_error = args.c * eps_over_sensitivity;
    let ceil_log2_delta = ceil_log2_u64(args.sensitivity as u64) as usize;

    let exp_neg_eps_over_sensitivity = (-eps_over_sensitivity).exp();
    let expected_absolute_error =
        (2.0 * exp_neg_eps_over_sensitivity) / (1.0 - (-2.0 * eps_over_sensitivity).exp());
    let expected_squared_error =
        (2.0 * exp_neg_eps_over_sensitivity) / (1.0 - exp_neg_eps_over_sensitivity).powi(2);

    let ctx = PlanCtx {
        eps_over_sensitivity,
        max_ai_error,
        ceil_log2_delta,
        delta: args.delta,
        lookahead: !args.no_lookahead,
        search: !args.no_lookahead && !args.no_search,
    };
    let choices = plan(&ctx)?;
    let nu_i: Vec<usize> = choices.iter().map(|c| c.nu).collect();
    let tau_i: Vec<u64> = choices.iter().map(|c| c.tau).collect();

    let out = OutputParams {
        d: args.d,
        n: args.n,
        sensitivity: args.sensitivity,
        nu_i,
        tau_i,
    };

    let toml_text = toml::to_string_pretty(&out)?;

    match args.out {
        Some(path) => {
            fs::write(&path, toml_text)?;
            if !args.benchmark_output {
                println!("Wrote parameter file to {path}");
            }
        }
        None => {
            if !args.benchmark_output {
                println!("{toml_text}");
            }
        }
    }

    if args.benchmark_output {
        println!("ideal-epsilon={:.15e}", args.epsilon);
        println!("ideal-delta={:.15e}", args.delta);
        println!("parameter-generation-sensitivity={}", args.sensitivity);
        println!("parameter-generation-c={:.15e}", args.c);
        println!("ideal-expected-absolute-error={:.15e}", expected_absolute_error);
        println!("ideal-expected-squared-error={:.15e}", expected_squared_error);
    } else {
        println!("expected absolute error = {:.15e}", expected_absolute_error);
        println!("expected squared error  = {:.15e}", expected_squared_error);
    }

    Ok(())
}
