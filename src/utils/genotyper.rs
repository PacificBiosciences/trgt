use std::str::FromStr;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Genotyper {
    Size,
    Cluster,
    Ssr,
    SsrLrt,
}

impl FromStr for Genotyper {
    type Err = &'static str;
    fn from_str(genotyper: &str) -> Result<Self, Self::Err> {
        match genotyper {
            "size" => Ok(Genotyper::Size),
            "cluster" => Ok(Genotyper::Cluster),
            "ssr" => Ok(Genotyper::Ssr),
            "ssr-lrt" => Ok(Genotyper::SsrLrt),
            _ => Err("Invalid genotyper"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_all_genotyper_names() {
        assert_eq!("size".parse::<Genotyper>(), Ok(Genotyper::Size));
        assert_eq!("cluster".parse::<Genotyper>(), Ok(Genotyper::Cluster));
        assert_eq!("ssr".parse::<Genotyper>(), Ok(Genotyper::Ssr));
        assert_eq!("ssr-lrt".parse::<Genotyper>(), Ok(Genotyper::SsrLrt));
        assert!("".parse::<Genotyper>().is_err());
        assert!("unknown".parse::<Genotyper>().is_err());
    }
}
