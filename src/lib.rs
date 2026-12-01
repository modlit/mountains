//! Landscape evolution: uplift, river incision by the stream-power law, and hillslope creep.
//!
//!   dh/dt = U - K A^m S + D lap(h)
//!
//! Rivers are routed down the steepest of the 8 neighbours. Closed hollows hold lakes: a
//! priority flood (Barnes, Lehman & Mulla 2014) finds the water surface, rivers flow across
//! lakes to their outlets, and lake beds do not erode. Incision is solved implicitly, node by
//! node from the outlets upstream (Braun & Willett 2013), so the time step can be large.
//! The four edges are held at sea level.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

const NB: [(i32, i32); 8] = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1)];

pub struct Land {
    pub n: usize,
    pub dx: f64,        // metres
    pub h: Vec<f64>,    // ground, metres
    pub w: Vec<f64>,    // water surface (= ground except in lakes)
    pub u: Vec<f64>,    // where the ground rises: 0 = not at all, 1 = at the full rate
    pub urate: f64,     // uplift rate, metres per year
    pub lakes: Vec<bool>,
    pub kf: Vec<f64>,   // erodibility multiplier (1 = ordinary rock, small = hard)
    pub rec: Vec<u32>,  // receiver: where this node's water goes
    pub dist: Vec<f64>, // distance to receiver
    pub stack: Vec<u32>,
    pub area: Vec<f64>, // drainage area, m^2
    pub k: f64,         // erodibility, m^(1-2m) / yr
    pub m: f64,
    pub d: f64,         // hillslope diffusivity, m^2 / yr
    pub dt: f64,        // years
    pub t: f64,
    closed: Vec<bool>,
    tmp: Vec<f64>,
    rng: u64,
}

#[derive(PartialEq)]
struct Item(f64, u64, u32);
impl Eq for Item {}
impl Ord for Item {
    // min-heap on height, first-in first-out on ties
    fn cmp(&self, o: &Self) -> Ordering {
        o.0.partial_cmp(&self.0).unwrap_or(Ordering::Equal).then(o.1.cmp(&self.1))
    }
}
impl PartialOrd for Item {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) }
}

impl Land {
    pub fn new(n: usize, size_m: f64, seed: u64) -> Land {
        let nn = n * n;
        let mut l = Land {
            n, dx: size_m / n as f64,
            h: vec![0.0; nn], w: vec![0.0; nn], u: vec![0.0; nn], urate: 1e-3, lakes: vec![false; nn], kf: vec![1.0; nn],
            rec: (0..nn as u32).collect(), dist: vec![1.0; nn], stack: Vec::with_capacity(nn),
            area: vec![0.0; nn],
            k: 2e-5, m: 0.45, d: 0.05, dt: 2e4, t: 0.0,
            closed: vec![false; nn], tmp: vec![0.0; nn], rng: seed.wrapping_mul(0x9E3779B97F4A7C15) | 1,
        };
        l.roughen(1.0);
        l.route();
        l
    }

    fn rand(&mut self) -> f64 {
        self.rng ^= self.rng << 13; self.rng ^= self.rng >> 7; self.rng ^= self.rng << 17;
        (self.rng >> 11) as f64 / (1u64 << 53) as f64
    }

    pub fn edge(&self, i: usize) -> bool {
        let (x, y) = (i % self.n, i / self.n);
        x == 0 || y == 0 || x == self.n - 1 || y == self.n - 1
    }

    /// Small random bumps so that rivers have something to choose between.
    pub fn roughen(&mut self, amp: f64) {
        for i in 0..self.h.len() {
            let r = self.rand();
            if !self.edge(i) { self.h[i] += amp * r; }
        }
    }

    /// Water surface, flow directions, outlet-first order and drainage area.
    pub fn route(&mut self) {
        let n = self.n;
        let nn = n * n;
        self.closed.iter_mut().for_each(|c| *c = false);
        self.stack.clear();
        let mut heap = BinaryHeap::with_capacity(4 * n);
        let mut count = 0u64;
        for i in 0..nn {
            if self.edge(i) {
                self.w[i] = self.h[i];
                self.closed[i] = true;
                heap.push(Item(self.w[i], count, i as u32));
                count += 1;
            }
        }
        while let Some(Item(wc, _, c)) = heap.pop() {
            self.stack.push(c);
            let (cx, cy) = ((c as usize % n) as i32, (c as usize / n) as i32);
            for (ox, oy) in NB {
                let (x, y) = (cx + ox, cy + oy);
                if x < 0 || y < 0 || x >= n as i32 || y >= n as i32 { continue; }
                let j = y as usize * n + x as usize;
                if self.closed[j] { continue; }
                self.closed[j] = true;
                // a hollow fills to just above its rim, so water can always find a way out
                let wj = self.h[j].max(wc + 1e-4 * (1.0 + wc.abs() * 1e-6));
                self.w[j] = wj;
                heap.push(Item(wj, count, j as u32));
                count += 1;
            }
        }
        for i in 0..nn { self.lakes[i] = self.w[i] > self.h[i] + 1e-3; }
        // steepest descent on the water surface
        let dx = self.dx;
        for i in 0..nn {
            self.rec[i] = i as u32;
            self.dist[i] = dx;
            if self.edge(i) { continue; }
            let (cx, cy) = ((i % n) as i32, (i / n) as i32);
            let mut best = 0.0;
            for (ox, oy) in NB {
                let j = (cy + oy) as usize * n + (cx + ox) as usize;
                let dd = if ox != 0 && oy != 0 { dx * std::f64::consts::SQRT_2 } else { dx };
                let s = (self.w[i] - self.w[j]) / dd;
                if s > best { best = s; self.rec[i] = j as u32; self.dist[i] = dd; }
            }
        }
        let cell = dx * dx;
        self.area.iter_mut().for_each(|a| *a = cell);
        for &i in self.stack.iter().rev() {
            let r = self.rec[i as usize] as usize;
            if r != i as usize { let a = self.area[i as usize]; self.area[r] += a; }
        }
    }

    /// Under a lake, as of the last routing.
    pub fn lake(&self, i: usize) -> bool { self.lakes[i] }

    pub fn step(&mut self) {
        let nn = self.n * self.n;
        let dt = self.dt;
        for i in 0..nn {
            if !self.edge(i) { self.h[i] += self.u[i] * self.urate * dt; }
        }
        self.route();
        // implicit stream power with n = 1, outlets first so each receiver is already updated
        for s in 0..nn {
            let i = self.stack[s] as usize;
            let r = self.rec[i] as usize;
            if r == i || self.lake(i) { continue; }
            let base = if self.lake(r) { self.w[r] } else { self.h[r] };
            let f = self.k * self.kf[i] * dt * self.area[i].powf(self.m) / self.dist[i];
            if self.h[i] > base { self.h[i] = (self.h[i] + f * base) / (1.0 + f); }
        }
        self.diffuse();
        self.t += dt;
        // keep the water surface in step with the eroded ground for drawing
        for i in 0..nn { if !self.lake(i) { self.w[i] = self.h[i]; } }
    }

    fn diffuse(&mut self) {
        if self.d <= 0.0 { return; }
        let n = self.n;
        let c = self.d * self.dt / (self.dx * self.dx);
        let sub = (c / 0.2).ceil().max(1.0) as usize;
        let c = c / sub as f64;
        for _ in 0..sub {
            self.tmp.copy_from_slice(&self.h);
            for y in 1..n - 1 {
                for x in 1..n - 1 {
                    let i = y * n + x;
                    let t = &self.tmp;
                    self.h[i] += c * (t[i - 1] + t[i + 1] + t[i - n] + t[i + n] - 4.0 * t[i]);
                }
            }
        }
    }

    /// Gaussian brush. kind 0: lift the ground now (metres); 1: set where it rises (0 to 1);
    /// 2: set erodibility multiplier.
    pub fn brush(&mut self, cx: f64, cy: f64, radius: f64, kind: u32, amount: f64, strength: f64) {
        let n = self.n as i32;
        let r = (2.0 * radius).ceil() as i32;
        let (ix, iy) = (cx.round() as i32, cy.round() as i32);
        for y in (iy - r).max(1)..=(iy + r).min(n - 2) {
            for x in (ix - r).max(1)..=(ix + r).min(n - 2) {
                let d2 = ((x as f64 - cx).powi(2) + (y as f64 - cy).powi(2)) / (radius * radius);
                let g = (-d2).exp();
                if g < 0.01 { continue; }
                let i = (y * n + x) as usize;
                match kind {
                    0 => self.h[i] += amount * g,
                    1 => self.u[i] += (amount - self.u[i]) * (g * strength).min(1.0),
                    _ => self.kf[i] += (amount - self.kf[i]) * (g * strength).min(1.0),
                }
            }
        }
        if kind == 0 { self.route(); }
    }
}

// ---------------- WebAssembly interface ----------------

struct App { land: Land, out: Vec<f32> }
static mut APP: Option<App> = None;
#[allow(static_mut_refs)]
fn app() -> &'static mut App { unsafe { APP.as_mut().unwrap() } }

#[no_mangle]
pub extern "C" fn init(n: u32, size_km: f64, seed: u32) {
    let land = Land::new(n as usize, size_km * 1000.0, seed as u64);
    let nn = (n * n) as usize;
    unsafe { APP = Some(App { land, out: vec![0.0; 5 * nn] }); }
}
#[no_mangle] pub extern "C" fn set_k(v: f64) { app().land.k = v; }
#[no_mangle] pub extern "C" fn set_m(v: f64) { app().land.m = v; }
#[no_mangle] pub extern "C" fn set_d(v: f64) { app().land.d = v; }
#[no_mangle] pub extern "C" fn set_dt(v: f64) { app().land.dt = v; }
#[no_mangle] pub extern "C" fn time() -> f64 { app().land.t }
#[no_mangle] pub extern "C" fn dx() -> f64 { app().land.dx }
#[no_mangle] pub extern "C" fn step(k: u32) { for _ in 0..k { app().land.step(); } }
#[no_mangle] pub extern "C" fn brush(x: f64, y: f64, r: f64, kind: u32, amount: f64, strength: f64) {
    app().land.brush(x, y, r, kind, amount, strength);
}
#[no_mangle] pub extern "C" fn set_uplift_rate(v: f64) { app().land.urate = v; }
/// The whole interior rises (1) or none of it (0).
#[no_mangle] pub extern "C" fn set_uplift_all(v: f64) {
    let l = &mut app().land;
    for i in 0..l.u.len() { l.u[i] = if l.edge(i) { 0.0 } else { v }; }
}
#[no_mangle] pub extern "C" fn set_rock_all(v: f64) { app().land.kf.iter_mut().for_each(|k| *k = v); }
#[no_mangle] pub extern "C" fn flatten(amp: f64) {
    let l = &mut app().land;
    l.h.iter_mut().for_each(|h| *h = 0.0);
    l.roughen(amp);
    l.t = 0.0;
    l.route();
}
/// Fill the output buffer and return a pointer to it: five n*n float fields one after another,
/// [water surface m | log10 drainage area m^2 | lake depth m | where it rises 0-1 | erodibility multiplier].
#[no_mangle] pub extern "C" fn snapshot() -> *const f32 {
    let a = app();
    let l = &a.land;
    let nn = l.h.len();
    for i in 0..nn {
        a.out[i] = l.w[i] as f32;
        a.out[nn + i] = l.area[i].log10() as f32;
        a.out[2 * nn + i] = (l.w[i] - l.h[i]).max(0.0) as f32;
        a.out[3 * nn + i] = l.u[i] as f32;
        a.out[4 * nn + i] = l.kf[i] as f32;
    }
    a.out.as_ptr()
}
#[no_mangle] pub extern "C" fn max_height() -> f64 { app().land.h.iter().cloned().fold(0.0, f64::max) }

#[cfg(test)]
mod tests {
    use super::*;

    fn rising(n: usize, u: f64) -> Land {
        let mut l = Land::new(n, n as f64 * 500.0, 7);
        l.urate = u;
        for i in 0..n * n { if !l.edge(i) { l.u[i] = 1.0; } }
        l
    }

    #[test]
    fn every_node_drains_to_the_edge() {
        let mut l = Land::new(64, 32_000.0, 3);
        l.brush(32.0, 32.0, 6.0, 0, -50.0, 1.0); // dig a pit: it must hold a lake, not trap the river
        let n = 64;
        assert_eq!(l.stack.len(), n * n);
        let total: f64 = (0..n * n).filter(|&i| l.edge(i)).map(|i| l.area[i]).sum();
        let all = (n * n) as f64 * l.dx * l.dx;
        assert!((total - all).abs() / all < 1e-12, "{total} vs {all}");
        assert!((0..n * n).any(|i| l.lake(i)));
        for i in 0..n * n {
            let r = l.rec[i] as usize;
            if !l.edge(i) { assert!(l.w[r] < l.w[i]); }
        }
    }

    #[test]
    fn reaches_the_steady_state_slope_area_law() {
        // At steady state uplift balances incision, so along rivers S = (U/K) A^-m.
        let mut l = rising(96, 1e-3);
        l.d = 0.0;
        for _ in 0..3000 { l.step(); }
        let h0 = l.h.clone();
        l.step();
        let change = l.h.iter().zip(&h0).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(change < 1e-3 * l.dt * 0.01, "not steady: {change}");
        let mut worst: f64 = 0.0;
        for i in 0..l.h.len() {
            let r = l.rec[i] as usize;
            if r == i || l.lake(i) || l.edge(r) { continue; }
            let s = (l.h[i] - l.h[r]) / l.dist[i];
            let want = 1e-3 / l.k * l.area[i].powf(-l.m);
            worst = worst.max((s / want - 1.0).abs());
        }
        assert!(worst < 0.02, "worst relative misfit {worst}");
    }

    #[test]
    fn hard_rock_stands_higher() {
        let mut soft = rising(64, 1e-3);
        let mut hard = rising(64, 1e-3);
        hard.kf.iter_mut().for_each(|k| *k = 0.3);
        for _ in 0..400 { soft.step(); hard.step(); }
        let mean = |l: &Land| l.h.iter().sum::<f64>() / l.h.len() as f64;
        assert!(mean(&hard) > 2.0 * mean(&soft), "{} vs {}", mean(&hard), mean(&soft));
    }

    #[test]
    fn creep_rounds_a_bump_and_keeps_its_volume() {
        let mut l = Land::new(64, 32_000.0, 1);
        l.h.iter_mut().for_each(|h| *h = 0.0);
        l.k = 0.0;
        l.d = 5.0;
        l.brush(32.0, 32.0, 4.0, 0, 100.0, 1.0);
        let v0: f64 = l.h.iter().sum();
        let p0 = l.h.iter().cloned().fold(0.0, f64::max);
        for _ in 0..50 { l.step(); }
        let v1: f64 = l.h.iter().sum();
        let p1 = l.h.iter().cloned().fold(0.0, f64::max);
        assert!(p1 < 0.8 * p0);
        assert!((v1 - v0).abs() / v0 < 1e-4, "{v0} {v1}"); // a sliver leaks out at the sea-level edges
    }
}
