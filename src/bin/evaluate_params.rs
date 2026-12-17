use clap::Parser;
use serde::Deserialize;
use std::fs;

#[derive(Parser, Debug)]
#[command(author, version, about = "Evaluate epsilon and delta from selected quantized parameters")]
struct Args {
    /// Path to parameter TOML (same schema as params/example_params.toml)
    #[arg(long, default_value = "params/example_params.toml")]
    params: String,

    /// Print machine-readable benchmark key/value lines.
    #[arg(long, default_value_t = false)]
    benchmark_output: bool,
}

#[derive(Deserialize, Debug)]
struct Params {
    sensitivity: usize,
    nu_i: Vec<usize>,
    tau_i: Vec<u64>,
}

fn p_from_quantized(nu: usize, tau: u64) -> Result<f64, String> {
    if nu > 250 {
        return Err(format!("nu must be <= 250, got {nu}"));
    }
    let denom = 2f64.powi(nu as i32);
    let p = (tau as f64) / denom;
    if !(p.is_finite() && p > 0.0 && p < 1.0) {
        return Err(format!("quantized probability must be in (0,1), got {p} from nu={nu}, tau={tau}"));
    }
    Ok(p)
}

fn logit(p: f64) -> Result<f64, String> {
    if !(p.is_finite() && p > 0.0 && p < 1.0) {
        return Err(format!("logit requires p in (0,1), got {p}"));
    }
    Ok((p / (1.0 - p)).ln())
}

fn ceil_log2_u64(x: u64) -> u32 {
    if x <= 1 {
        0
    } else {
        64 - (x - 1).leading_zeros()
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    let contents = fs::read_to_string(&args.params)
        .map_err(|e| format!("failed to read {}: {e}", args.params))?;
    let params: Params = toml::from_str(&contents)
        .map_err(|e| format!("failed to parse TOML params: {e}"))?;

    if params.sensitivity == 0 {
        return Err("sensitivity must be >= 1".into());
    }
    if params.nu_i.len() != params.tau_i.len() {
        return Err(format!(
            "nu_i length ({}) must equal tau_i length ({})",
            params.nu_i.len(),
            params.tau_i.len()
        )
        .into());
    }
    let gamma = params.nu_i.len();

    let mut p_i = Vec::with_capacity(gamma);
    for idx in 0..gamma {
        p_i.push(p_from_quantized(params.nu_i[idx], params.tau_i[idx])?);
    }

    let mut a_hat_i = Vec::with_capacity(gamma);
    let mut a_max = f64::NEG_INFINITY;
    let mut prefix_logit = 0.0f64;
    for p in &p_i {
        let ai = -logit(*p)? + prefix_logit;
        a_hat_i.push(ai);
        if ai > a_max {
            a_max = ai;
        }
        prefix_logit += logit(*p)?;
    }

    let epsilon = (params.sensitivity as f64) * a_max;

    let ceil_log2_delta = ceil_log2_u64(params.sensitivity as u64) as usize;
    let delta = if ceil_log2_delta >= p_i.len() {
        1.0
    } else {
        p_i[ceil_log2_delta..].iter().product::<f64>()
    };

    let coins_per_dim: usize = 2 * params.nu_i.iter().sum::<usize>();

    if args.benchmark_output {
        println!("real-epsilon={:.15e}", epsilon);
        println!("real-delta={:.15e}", delta);
        println!("coins-per-dim={}", coins_per_dim);
    } else {
        for (i, ai) in a_hat_i.iter().enumerate() {
            println!("a_hat_{i} = {:.15e}", ai);
        }
        println!("epsilon       = {:.15e}", epsilon);
        println!("delta         = {:.15e}", delta);
        println!("coins per dim = {}", coins_per_dim);
    }

    Ok(())
}
