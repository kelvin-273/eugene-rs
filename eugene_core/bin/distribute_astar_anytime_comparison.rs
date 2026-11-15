//! Compare time to a proven optimal solution on instances of min_loci..=max_loci.
//! Enumerate exhaustively below 10 loci; sample randomly at 10 loci and above.
//!
//! Run with `cargo run --release -p eugene_core --bin distribute-astar-anytime-comparison
//! -- --min-loci 10 --max-loci 12 --repetitions 3 --samples 100`. Defaults: 2..=7 loci,
//! 3 repetitions per instance, 100 random samples per size. Random sampling uses a fixed seed,
//! permits duplicates, and is not uniform over instances.
//! CSV timings go to stdout; aggregate timings go to stderr. Instance generation,
//! correctness checks, and CSV output are outside the timed sections.

use eugene_core::plants::dist_array::{DistArray, DistArrayGenerator, DistArrayGeneratorRandom};
use eugene_core::solvers::base_min_crossings_distribute_astar::{
    breeding_program_distribute_general, Config,
};
use eugene_core::solvers::base_min_crossings_distribute_astar_anytime::breeding_program_distribute_anytime;
use rand::{rngs::StdRng, SeedableRng};
use std::hint::black_box;
use std::io::{self, BufWriter, Write};
use std::time::{Duration, Instant};

const WEIGHTS: [f64; 3] = [1.2, 1.5, 1.8];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let mut values = [7usize, 3, 100, 2];
    let names = ["--max-loci", "--repetitions", "--samples", "--min-loci"];
    let mut seen = [false; 4];
    let mut positional = 0;
    while let Some(arg) = args.next() {
        if arg == "--help" || arg == "-h" {
            println!("Usage: distribute-astar-anytime-comparison [OPTIONS]");
            println!("  --min-loci N      Minimum loci, inclusive [default: 2]");
            println!("  --max-loci N      Maximum loci, inclusive [default: 7]");
            println!("  --repetitions N   Runs per instance [default: 3]");
            println!("  --samples N       Random instances per size at >=10 loci [default: 100]");
            println!("  -h, --help        Print help");
            println!("Values also accept --option=N. Legacy positional order: max_loci repetitions samples min_loci.");
            println!("Exhaustive below 10 loci; random sampling otherwise (seed 42).");
            println!("CSV on stdout, summary on stderr.");
            return Ok(());
        }
        let (index, value) = if arg.starts_with('-') {
            let (name, inline) = arg
                .split_once('=')
                .map_or((arg.as_str(), None), |(name, value)| (name, Some(value)));
            let index = names
                .iter()
                .position(|&option| option == name)
                .ok_or_else(|| format!("unknown option {name}; use --help"))?;
            let value = match inline {
                Some(value) => value.to_owned(),
                None => args
                    .next()
                    .ok_or_else(|| format!("missing value for {name}"))?,
            };
            (index, value)
        } else {
            if positional >= values.len() {
                return Err("too many positional arguments; use --help".into());
            }
            let index = positional;
            positional += 1;
            (index, arg)
        };
        if seen[index] {
            return Err(format!("{} specified more than once", names[index]).into());
        }
        values[index] = value.parse::<usize>().map_err(|_| {
            format!(
                "{} requires a nonnegative integer, got {value:?}",
                names[index]
            )
        })?;
        seen[index] = true;
    }
    let [max_loci, repetitions, samples, min_loci] = values;
    if min_loci < 2 || min_loci > max_loci || repetitions == 0 || samples == 0 {
        return Err(
            "require 2 <= min_loci <= max_loci; repetitions and samples must be positive".into(),
        );
    }
    if cfg!(debug_assertions) {
        eprintln!("Use --release for meaningful benchmark timings.");
    }

    // The anytime solver internally uses exactly this configuration too.
    let config = Config::new(false, false, false, None);
    let mut csv = BufWriter::new(io::stdout().lock());
    writeln!(
        csv,
        "n_loci,instance,repeat,method,weight,crossings,elapsed_ns"
    )?;
    let mut totals = [Duration::ZERO; 4];
    let mut instances = 0usize;
    let mut rng = StdRng::seed_from_u64(42);

    for n_loci in min_loci..=max_loci {
        let generator: Box<dyn Iterator<Item = DistArray> + '_> = if n_loci >= 10 {
            Box::new(DistArrayGeneratorRandom::with_rng(n_loci, &mut rng).take(samples))
        } else {
            Box::new(DistArrayGenerator::new(n_loci))
        };
        for xs in generator {
            instances += 1;
            for repeat in 0..repetitions {
                let mut elapsed = [Duration::ZERO; 4];
                let mut crossings = [0usize; 4];
                // Rotate execution order to reduce systematic ordering bias.
                for offset in 0..4 {
                    let method = (repeat + offset) % 4;
                    let start = Instant::now();
                    if method == 0 {
                        let result =
                            black_box(breeding_program_distribute_general(black_box(&xs), &config));
                        elapsed[method] = start.elapsed();
                        crossings[method] = result
                            .expect("optimal A* must solve a generated instance")
                            .objective()
                            .expect("optimal A* must return an objective");
                    } else {
                        // Time the entire search, including proving that the final
                        // incumbent is optimal, rather than only its first solution.
                        let result = black_box(
                            breeding_program_distribute_anytime(
                                black_box(&xs),
                                WEIGHTS[method - 1],
                            )
                            .last(),
                        );
                        elapsed[method] = start.elapsed();
                        crossings[method] = result
                            .expect("anytime A* must solve a generated instance")
                            .crossings();
                    }
                }
                for method in 0..4 {
                    assert_eq!(
                        crossings[method], crossings[0],
                        "objective mismatch for {xs:?}, method {method}"
                    );
                    totals[method] += elapsed[method];
                    let (name, weight) = if method == 0 {
                        ("optimal", 1.0)
                    } else {
                        ("anytime", WEIGHTS[method - 1])
                    };
                    writeln!(
                        csv,
                        "{n_loci},\"{xs:?}\",{},{name},{weight:.1},{},{}",
                        repeat + 1,
                        crossings[method],
                        elapsed[method].as_nanos()
                    )?;
                }
            }
        }
        csv.flush()?;
    }

    eprintln!("{instances} instances, {repetitions} repetitions each; all objectives match.");
    eprintln!("Optimal A*: {:.6} s total", totals[0].as_secs_f64());
    for (index, weight) in WEIGHTS.iter().enumerate() {
        eprintln!(
            "Anytime A* (weight {weight:.1}): {:.6} s total, {:.3}x speedup over optimal A*",
            totals[index + 1].as_secs_f64(),
            totals[0].as_secs_f64() / totals[index + 1].as_secs_f64()
        );
    }
    Ok(())
}
