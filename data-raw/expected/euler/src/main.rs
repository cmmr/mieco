// Fits diagrams with eunoia 1.12.1, for data-raw/expected/euler.r.
//
// In: a line per diagram, "shape loss eps k v1 ... vm": the regions' sizes, by
// bit mask, exclusive. Out: a line per diagram: loss, stress, diag_error, the
// regions' fitted areas, by mask, and each set's x, y, a, b and angle.
// eunoia's defaults (10 restarts, or 3 for up to 3 sets; its Levenberg-
// Marquardt fits with the CMA-ES escape) with seed 1, but for tolerances
// tight enough to compare layouts.
use eunoia::geometry::shapes::{Circle, Ellipse};
use eunoia::loss::LossType;
use eunoia::{Combination, DiagramSpecBuilder, Fitter, InputType};
use std::io::BufRead;

fn main() {
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        let v: Vec<&str> = line.split_whitespace().collect();
        let eps: f64 = v[2].parse().unwrap();
        let loss = match v[1] {
            "sum_squared" => LossType::SumSquared,
            "sum_squared_region_error" => LossType::SumSquaredRegionError,
            "stress" => LossType::Stress,
            "sum_absolute" => LossType::SmoothSumAbsolute { eps },
            "sum_absolute_region_error" => LossType::SmoothSumAbsoluteRegionError { eps },
            "log_sum_absolute" => LossType::SmoothLogSumAbsolute { eps },
            other => panic!("unknown loss {other}"),
        };
        let k: usize = v[3].parse().unwrap();
        let w: Vec<f64> = v[4..].iter().map(|s| s.parse().unwrap()).collect();
        let nm = ["A", "B", "C", "D", "E"];
        let sets = |m: usize| -> Vec<&str> { (0..k).filter(|i| m >> i & 1 == 1).map(|i| nm[i]).collect() };

        let mut b = DiagramSpecBuilder::new();
        for i in 0..k {
            b = b.set(nm[i], w[(1 << i) - 1]);
        }
        for m in 1..(1usize << k) {
            if sets(m).len() > 1 {
                b = b.intersection(&sets(m), w[m - 1]);
            }
        }
        let spec = b.input_type(InputType::Exclusive).build().unwrap();

        macro_rules! run {
            ($S:ty, $par:expr) => {{
                let fit = Fitter::<$S>::new(&spec)
                    .seed(1)
                    .loss_type(loss)
                    .tolerance(1e-12)
                    .xtol(1e-12)
                    .gtol(1e-12)
                    .max_iterations(5000)
                    .fit()
                    .unwrap();
                let mut out = vec![fit.loss(), fit.stress(), fit.diag_error()];
                for m in 1..(1usize << k) {
                    out.push(*fit.fitted().get(&Combination::new(&sets(m))).unwrap_or(&0.0));
                }
                for i in 0..k {
                    let p: [f64; 5] = $par(fit.shape_for_set(nm[i]).unwrap());
                    out.extend(p);
                }
                println!("{}", out.iter().map(|x| format!("{x:.17e}")).collect::<Vec<_>>().join(" "));
            }};
        }
        if v[0] == "circle" {
            run!(Circle, |s: &Circle| [s.center().x(), s.center().y(), s.radius(), s.radius(), 0.0])
        } else {
            run!(Ellipse, |s: &Ellipse| [
                s.center().x(),
                s.center().y(),
                s.semi_major(),
                s.semi_minor(),
                s.rotation()
            ])
        }
    }
}
