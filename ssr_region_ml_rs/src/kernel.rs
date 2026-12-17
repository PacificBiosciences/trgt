//! Copy-interpolated, tempered, floored reference-panel error kernel (S4).
//!
//! Mirrors the Python `KernelBank` / `GenericBank` in
//! `pipeline/ssr_region_ml/scripts/kernel.py`. Array accumulation order is kept
//! sequential to stay within 1e-12 of the Python/numpy reference.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

pub use crate::panel_data::PanelData;

pub const MAXD: i32 = 80;
pub const EPS: f64 = 1e-7;

/// Number of delta bins: deltas `-MAXD..=MAXD`.
const NBINS: usize = (2 * MAXD + 1) as usize;

/// Cache of `(unit, allele_len)` -> log kernel array.
type LogkCache = HashMap<(usize, i32), Rc<Vec<f64>>>;

/// Panel kernel tables mirrored from Python `KernelBank`.
#[derive(Clone)]
struct KernelBank {
    /// `(unit, copy)` -> log of normalised delta kernel.
    logk: HashMap<(usize, i32), Vec<f64>>,
    /// Sorted unique copy numbers present per unit (in-range rows only).
    copies: HashMap<usize, Vec<i32>>,
    /// Sorted units present in the panel data.
    units: Vec<usize>,
}

impl KernelBank {
    fn from_panel(data: &PanelData) -> Self {
        // Preserve Python dict insertion order for each (unit, copy): accumulate
        // fractions per delta in order of first appearance in the table.
        let mut dist: HashMap<(usize, i32), Vec<(i32, f64)>> = HashMap::new();
        for &(u8_unit, u8_copy, delta, fraction) in data.delta {
            let unit = u8_unit as usize;
            let copy = u8_copy as i32;
            let delta = delta as i32;
            if !(-MAXD..=MAXD).contains(&delta) {
                continue;
            }
            let deltas = dist.entry((unit, copy)).or_default();
            if let Some(slot) = deltas.iter_mut().find(|(d, _)| *d == delta) {
                slot.1 += fraction;
            } else {
                deltas.push((delta, fraction));
            }
        }

        let mut copies: HashMap<usize, Vec<i32>> = HashMap::new();
        for &(unit, copy) in dist.keys() {
            copies.entry(unit).or_default().push(copy);
        }
        for cs in copies.values_mut() {
            cs.sort_unstable();
        }
        let mut units: Vec<usize> = copies.keys().copied().collect();
        units.sort_unstable();

        let mut logk: HashMap<(usize, i32), Vec<f64>> = HashMap::with_capacity(dist.len());
        for ((unit, copy), deltas) in dist {
            let mut arr = vec![EPS; NBINS];
            for (delta, p) in deltas {
                arr[(delta + MAXD) as usize] += p;
            }
            let mut sum = 0.0;
            for x in &arr {
                sum += *x;
            }
            for x in &mut arr {
                *x /= sum;
                *x = x.ln();
            }
            logk.insert((unit, copy), arr);
        }

        Self {
            logk,
            copies,
            units,
        }
    }

    fn resolve_unit(&self, unit: usize) -> usize {
        if self.copies.contains_key(&unit) {
            return unit;
        }
        let mut best = self.units[0];
        let mut best_dist = best.abs_diff(unit);
        for &u in &self.units[1..] {
            let d = u.abs_diff(unit);
            if d < best_dist {
                best = u;
                best_dist = d;
            }
        }
        best
    }

    /// Nearest copy within `unit`'s sorted copy list (ties prefer the smaller copy).
    fn nearest_copy(&self, unit: usize, copy: i32) -> i32 {
        let unit = self.resolve_unit(unit);
        let cs = &self.copies[&unit];
        let mut best = cs[0];
        let mut best_dist = (best as i64 - copy as i64).abs();
        for &c in &cs[1..] {
            let d = (c as i64 - copy as i64).abs();
            if d < best_dist {
                best = c;
                best_dist = d;
            }
        }
        best
    }

    fn smooth_panel_logk(&self, unit: usize, copy: i32, sigma: f64) -> Vec<f64> {
        let unit = self.resolve_unit(unit);
        let cs = &self.copies[&unit];
        let qcopy = copy.clamp(cs[0], cs[cs.len() - 1]);

        let mut ws: Vec<f64> = cs
            .iter()
            .map(|&c| {
                let z = (qcopy - c) as f64 / sigma;
                (-0.5 * z * z).exp()
            })
            .collect();
        let mut tot = 0.0;
        for w in &ws {
            tot += *w;
        }
        if tot <= 0.0 {
            // Fallback: one-hot weight at the copy nearest qcopy (ties -> smaller).
            let nearest = self.nearest_copy(unit, qcopy);
            let best_idx = cs
                .iter()
                .position(|&c| c == nearest)
                .expect("nearest copy must exist in unit copy list");
            ws = vec![0.0; cs.len()];
            ws[best_idx] = 1.0;
            tot = 0.0;
            for w in &ws {
                tot += *w;
            }
        }

        let mut arr = vec![0.0; NBINS];
        for (i, &c) in cs.iter().enumerate() {
            let scale = ws[i] / tot;
            let lk = &self.logk[&(unit, c)];
            for j in 0..NBINS {
                arr[j] += scale * lk[j].exp();
            }
        }
        for x in &mut arr {
            *x += EPS;
        }
        let mut sum = 0.0;
        for x in &arr {
            sum += *x;
        }
        for x in &mut arr {
            *x /= sum;
            *x = x.ln();
        }
        arr
    }
}

#[derive(Clone)]
pub struct GenericBank {
    _data: &'static PanelData,
    sigma: f64,
    temper: f64,
    floor: f64,
    kb: KernelBank,
    cache: RefCell<LogkCache>,
}

impl GenericBank {
    pub fn embedded() -> Self {
        Self::new(PanelData::embedded(), 2.5, 0.8, 1e-4)
    }

    pub fn new(data: &'static PanelData, sigma: f64, temper: f64, floor: f64) -> Self {
        Self {
            _data: data,
            sigma,
            temper,
            floor,
            kb: KernelBank::from_panel(data),
            cache: RefCell::new(HashMap::new()),
        }
    }

    pub fn logk_for(&self, unit: usize, allele_len: i32) -> Rc<Vec<f64>> {
        if let Some(hit) = self.cache.borrow().get(&(unit, allele_len)) {
            return Rc::clone(hit);
        }

        // Python round() is banker's rounding; copy is floored at 3.
        let ratio = allele_len as f64 / unit.max(1) as f64;
        let copy = (ratio.round_ties_even() as i32).max(3);
        let lk = self.kb.smooth_panel_logk(unit, copy, self.sigma);

        let temper = self.temper;
        let floor = self.floor;
        let mut arr: Vec<f64> = lk.iter().map(|&v| v.exp().powf(temper) + floor).collect();
        let mut sum = 0.0;
        for x in &arr {
            sum += *x;
        }
        for x in &mut arr {
            *x /= sum;
            *x = x.ln();
        }

        let out = Rc::new(arr);
        self.cache
            .borrow_mut()
            .insert((unit, allele_len), Rc::clone(&out));
        out
    }

    pub fn kernel_matrix(&self, unit: usize, obs_lens: &[f64], alleles: &[i32]) -> Vec<Vec<f64>> {
        let log_eps = EPS.ln();
        let mut mat = vec![vec![0.0; alleles.len()]; obs_lens.len()];
        for (j, &allele) in alleles.iter().enumerate() {
            let logk = self.logk_for(unit, allele);
            for (i, &obs) in obs_lens.iter().enumerate() {
                let d = (obs - allele as f64).round_ties_even();
                mat[i][j] = if d.is_finite() && d >= -MAXD as f64 && d <= MAXD as f64 {
                    logk[(d as i32 + MAXD) as usize]
                } else {
                    log_eps
                };
            }
        }
        mat
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;

    fn fixture_path(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("fixtures")
            .join(name)
    }

    fn assert_close(got: &[f64], expected: &[f64], ctx: &str) {
        assert_eq!(got.len(), expected.len(), "{ctx}: length mismatch");
        for (i, (g, e)) in got.iter().zip(expected.iter()).enumerate() {
            // abs/rel tolerance 1e-12
            let tol = 1e-12 * e.abs().max(1.0);
            assert!(
                (g - e).abs() <= tol,
                "{ctx}: index {i}: got {g}, expected {e}, diff {}",
                (g - e).abs()
            );
        }
    }

    fn assert_close_at(got: &[f64], idxs: &[usize], expected: &[f64], ctx: &str) {
        assert_eq!(idxs.len(), expected.len());
        for (&i, &e) in idxs.iter().zip(expected.iter()) {
            let g = got[i];
            let tol = 1e-12 * e.abs().max(1.0);
            assert!(
                (g - e).abs() <= tol,
                "{ctx}: index {i}: got {g}, expected {e}, diff {}",
                (g - e).abs()
            );
        }
    }

    #[test]
    fn logk_cases_match_python_fixture_and_cache_hits() {
        let bank = GenericBank::embedded();
        let text = fs::read_to_string(fixture_path("kernel_logk_cases.json")).unwrap();
        let cases: serde_json::Value = serde_json::from_str(&text).unwrap();
        let cases = cases.as_array().unwrap();
        assert_eq!(cases.len(), 13);

        for case in cases {
            let unit = case["unit"].as_u64().unwrap() as usize;
            let allele_len = case["allele_len"].as_i64().unwrap() as i32;
            let expected: Vec<f64> = case["arr"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap())
                .collect();
            assert_eq!(expected.len(), 2 * MAXD as usize + 1);

            let got = bank.logk_for(unit, allele_len);
            assert_close(
                &got,
                &expected,
                &format!("logk unit={unit} allele_len={allele_len}"),
            );

            let again = bank.logk_for(unit, allele_len);
            assert!(
                Rc::ptr_eq(&got, &again),
                "cache hit must return the same Rc for unit={unit} allele_len={allele_len}"
            );
        }
    }

    #[test]
    fn matrix_cases_match_python_fixture() {
        let bank = GenericBank::embedded();
        let text = fs::read_to_string(fixture_path("kernel_matrix_cases.json")).unwrap();
        let cases: serde_json::Value = serde_json::from_str(&text).unwrap();
        let cases = cases.as_array().unwrap();
        assert_eq!(cases.len(), 4);

        for case in cases {
            let unit = case["unit"].as_u64().unwrap() as usize;
            let obs_lens: Vec<f64> = case["obs_lens"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_f64().unwrap())
                .collect();
            let alleles: Vec<i32> = case["alleles"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_i64().unwrap() as i32)
                .collect();
            let expected: Vec<Vec<f64>> = case["matrix"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| {
                    row.as_array()
                        .unwrap()
                        .iter()
                        .map(|v| v.as_f64().unwrap())
                        .collect()
                })
                .collect();

            let got = bank.kernel_matrix(unit, &obs_lens, &alleles);
            assert_eq!(got.len(), obs_lens.len());
            assert_eq!(got.len(), expected.len());
            for (i, (grow, erow)) in got.iter().zip(expected.iter()).enumerate() {
                assert_close(
                    grow,
                    erow,
                    &format!("matrix unit={unit} obs_lens={obs_lens:?} row={i}"),
                );
            }
        }
    }

    #[test]
    fn matrix_rounds_half_to_even_and_handles_out_of_range() {
        let bank = GenericBank::embedded();
        let log_eps = EPS.ln();
        let obs = [
            6.0,
            6.5,
            7.5,
            8.5,
            6.4,
            86.0,
            200.0,
            -200.0,
            f64::NAN,
            f64::INFINITY,
        ];
        let alleles = [6, 7];
        let mat = bank.kernel_matrix(2, &obs, &alleles);
        assert_eq!(mat.len(), obs.len());
        assert_eq!(mat[0].len(), 2);

        // allele 6: deltas via rint: 0, 0 (0.5 -> even 0), 2 (1.5 -> even 2), 2, 0, 80, OOR...
        let k6 = bank.logk_for(2, 6);
        let k7 = bank.logk_for(2, 7);
        // allele 7: deltas: -1, -1 (-0.5 -> -0), 0 (0.5 -> even 0), 2 (1.5 -> even 2), -1, 79, OOR...
        let expected_d6 = [
            Some(0i32),
            Some(0),
            Some(2),
            Some(2),
            Some(0),
            Some(80),
            None,
            None,
            None,
            None,
        ];
        let expected_d7 = [
            Some(-1i32),
            Some(0),
            Some(0),
            Some(2),
            Some(-1),
            Some(79),
            None,
            None,
            None,
            None,
        ];
        for (i, (&d6, &d7)) in expected_d6.iter().zip(expected_d7.iter()).enumerate() {
            let g6 = mat[i][0];
            let g7 = mat[i][1];
            match d6 {
                Some(d) => assert_eq!(g6, k6[(d + MAXD) as usize], "row {i} allele 6"),
                None => assert_eq!(g6, log_eps, "row {i} allele 6 OOR"),
            }
            match d7 {
                Some(d) => assert_eq!(g7, k7[(d + MAXD) as usize], "row {i} allele 7"),
                None => assert_eq!(g7, log_eps, "row {i} allele 7 OOR"),
            }
        }
        // Explicitly check OOR values equal ln(EPS).
        for &row in &[6usize, 7, 8, 9] {
            assert_eq!(mat[row][0], log_eps);
            assert_eq!(mat[row][1], log_eps);
        }
    }

    #[test]
    fn unit_fallback_uses_nearest_sorted_unit() {
        let bank = GenericBank::embedded();
        // Unit 1 is not in the panel; nearest unit is 2 (units are 2..=6).
        // Reference values from Python KernelBank/GenericBank for unit=1, allele_len=12.
        let got = bank.logk_for(1, 12);
        let idxs = [0usize, 1, 2, 3, 4, 78, 79, 80, 81, 82, 159, 160];
        let expected = [
            -7.223387979178612,
            -7.299089060553185,
            -7.095613756554922,
            -7.083426767084642,
            -6.929817080302547,
            -2.468485465285394,
            -2.889072963406578,
            -0.5765154682639408,
            -3.178873214109635,
            -2.4756840334395758,
            -9.492573817972845,
            -9.492573817972845,
        ];
        assert_close_at(&got, &idxs, &expected, "logk unit=1 allele=12 fallback");

        // Unit 0 falls back to unit 2 as well, and max(unit, 1) == 1 gives the same copy.
        let got0 = bank.logk_for(0, 12);
        assert_eq!(*got0, *got);

        // Direct smooth fallback: unit 7 -> nearest unit 6 (ties prefer smaller unit;
        // sorted units are 2..=6 so 6 is at distance 1).
        let kb = &bank.kb;
        let s7 = kb.smooth_panel_logk(7, 5, 2.5);
        let s6 = kb.smooth_panel_logk(6, 5, 2.5);
        assert_eq!(s7, s6);
    }

    #[test]
    fn copy_clamping_bottom_and_top() {
        let bank = GenericBank::embedded();

        // Unit 5 has copies [4, 5, 6]. allele_len=3 -> copy=3 clamps to 4;
        // allele_len=8 -> copy=round(8/5)=2 -> max(3,2)=3, also clamps to 4.
        let a3 = bank.logk_for(5, 3);
        let a8 = bank.logk_for(5, 8);
        assert_eq!(*a3, *a8);
        let idxs = [0usize, 1, 2, 78, 79, 80, 81, 82, 159, 160];
        let expected_floor = [
            -8.737812061516006,
            -9.416131194566365,
            -8.737812061516006,
            -3.508734916146059,
            -3.121810842702069,
            -0.44542469046435257,
            -1.9502043963493725,
            -3.3164906934641247,
            -9.416131194566365,
            -9.416131194566365,
        ];
        assert_close_at(
            &a3,
            &idxs,
            &expected_floor,
            "logk unit=5 allele=3 (clamped to copy 4)",
        );

        // Top clamp: copy 6 vs copy 20 both qcopy=6.
        let a30 = bank.logk_for(5, 30);
        let a100 = bank.logk_for(5, 100);
        assert_eq!(*a30, *a100);
        let expected_top = [
            -8.73974151955493,
            -9.41806065260529,
            -8.73974151955493,
            -3.5024879062796486,
            -3.0907141356923655,
            -0.4508539552245522,
            -1.9416810042269304,
            -3.3128167018974004,
            -9.41806065260529,
            -9.41806065260529,
        ];
        assert_close_at(
            &a30,
            &idxs,
            &expected_top,
            "logk unit=5 allele=30 (clamped to copy 6)",
        );
        assert_ne!(*a30, *a3);

        // Direct smooth clamping checks.
        let kb = &bank.kb;
        assert_eq!(
            kb.smooth_panel_logk(5, 1, 2.5),
            kb.smooth_panel_logk(5, 4, 2.5)
        );
        assert_eq!(
            kb.smooth_panel_logk(5, 100, 2.5),
            kb.smooth_panel_logk(5, 6, 2.5)
        );
        // Python reference sub-sample for smooth_panel_logk(5, 1, 2.5).
        let s5 = kb.smooth_panel_logk(5, 1, 2.5);
        let expected_s5 = [
            -11.44391940747846,
            -15.424762377205747,
            -11.44391940747846,
            -4.078426779641102,
            -3.593724485360199,
            -0.24618032382159882,
            -2.127688284469801,
            -3.83755057769717,
            -15.424762377205747,
            -15.424762377205747,
        ];
        assert_close_at(&s5, &idxs, &expected_s5, "smooth unit=5 copy=1");
    }

    #[test]
    fn smooth_weight_sum_fallback_is_one_hot_when_weights_underflow() {
        let kb = GenericBank::embedded().kb;
        // Unit 3 has copies [3,4,5,6,7,8,10,11,12,13,14,15,18,19,20]; copy 9 is absent.
        // With tiny sigma all Gaussian weights underflow to 0, so the fallback selects
        // the nearest copy (8, since 8 and 10 tie and the smaller copy wins).
        let s = kb.smooth_panel_logk(3, 9, 1e-9);
        let idxs = [0usize, 1, 79, 80, 81, 160];
        let expected = [
            -15.424972630171327,
            -15.424972630171327,
            -4.0396908888596625,
            -0.059798519394073615,
            -3.567615527458144,
            -15.424972630171327,
        ];
        assert_close_at(&s, &idxs, &expected, "smooth fallback one-hot");
        // The fallback is exactly the one-hot copy 8 kernel after renormalisation/floors.
        let s8 = kb.smooth_panel_logk(3, 8, 1e-9);
        assert_eq!(s, s8);
    }

    #[test]
    fn nearest_copy_falls_back_to_nearest_unit_and_prefers_smaller_copy_on_ties() {
        let kb = GenericBank::embedded().kb;

        // Unit 3 lacks copy 9; copies 8 and 10 tie -> smaller copy 8 wins.
        assert_eq!(kb.nearest_copy(3, 9), 8);
        // Exact copy present.
        assert_eq!(kb.nearest_copy(3, 10), 10);
        // Unit 1 is absent -> nearest unit is 2; unit 2 lacks 16 (has 15, 17).
        assert_eq!(kb.nearest_copy(1, 16), 15);
        // Unit 7 -> nearest unit 6 (copies [3, 4]); copy 5 clamps to 4 via nearest.
        assert_eq!(kb.nearest_copy(7, 5), 4);
        assert_eq!(kb.nearest_copy(0, 4), 4);
        // Extreme copy values pick the closest end of the copy list.
        assert_eq!(kb.nearest_copy(5, -10), 4);
        assert_eq!(kb.nearest_copy(5, 100), 6);
    }

    #[test]
    fn embedded_bank_smoke_and_clone() {
        let bank = GenericBank::embedded();
        let k = bank.logk_for(2, 12);
        assert_eq!(k.len(), 2 * MAXD as usize + 1);
        assert!(k.iter().all(|v| v.is_finite()));
        // ln of a normalised kernel over the in-range deltas is <= 0 (up to fp).
        let clone = bank.clone();
        let kc = clone.logk_for(2, 12);
        assert_eq!(*k, *kc);
        let m = clone.kernel_matrix(2, &[12.0], &[12]);
        assert_eq!(m.len(), 1);
        assert_eq!(m[0][0], k[MAXD as usize]);
    }

    #[test]
    fn new_with_custom_params_matches_python_reference() {
        // Non-default sigma/temper/floor built through GenericBank::new.
        let bank = GenericBank::new(PanelData::embedded(), 1.5, 0.9, 1e-6);
        // Python-derived reference (same recipe) for unit=4, allele_len=10.
        let got = bank.logk_for(4, 10);
        let idxs = [0usize, 79, 80, 81, 160];
        let expected = [
            -13.166596000401507,
            -5.385823702264634,
            -0.023135965858723774,
            -4.31178500495217,
            -13.166596087202972,
        ];
        assert_close_at(&got, &idxs, &expected, "custom params unit=4 allele=10");
    }
}
