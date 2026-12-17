use ssr_region_ml_rs::{cli, pipeline};

fn main() {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();
    let cli = cli::parse_args();
    if let Err(err) = pipeline::run(&cli) {
        eprintln!("error: {err:#}");
        std::process::exit(1);
    }
}
