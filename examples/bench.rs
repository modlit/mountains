fn main() {
    let mut l = mountains::Land::new(256, 128_000.0, 7);
    for i in 0..256 * 256 { if !l.edge(i) { l.u[i] = 1.0; } }
    let t0 = std::time::Instant::now();
    for s in 1..=600 {
        l.step();
        if s % 100 == 0 {
            let mx = l.h.iter().cloned().fold(0.0, f64::max);
            println!("{:.1} Myr  max {:.0} m  {:.2} ms/step", l.t / 1e6, mx, t0.elapsed().as_secs_f64() * 1e3 / s as f64);
        }
    }
}
