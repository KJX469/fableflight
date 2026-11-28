//! Turboprops: a gas turbine turning a constant-speed propeller through a
//! reduction gearbox.
//!
//! The turbine runs at constant revs in flight (the propeller's governor
//! holds them by moving the blades), so the power lever sets the fuel and
//! with it the shaft power, not the revs: the power answers in a second or
//! two where a fan's spools take several. What it can give is the lesser of
//!
//! - its thermodynamic power, set by the turbine's temperature limit, which
//!   falls as the air thins and warms: at a fixed turbine inlet temperature
//!   the mass flow goes as δ0/√θ0 and the work each kilogram gives falls as
//!   the inlet warms (the cycle's temperature ratio T4/T0 shrinks), together
//!   about as the inlet air's density, P ≈ P_rated δ0/θ0 (δ0 and θ0 the
//!   inlet's total pressure and temperature ratios); and
//! - the gearbox's torque limit times the revs, which an engine rated above
//!   its gearbox (the T56: 4,591 shp thermodynamic, 4,300 at its 19,600
//!   in-lb torque limit) holds as a flat rating until the thermodynamic power
//!   falls below it a couple of thousand feet up.
//!
//! The propeller is the shared blade-element one (prop.rs); the turbine's
//! torque is its power over the propeller's speed. The exhaust adds a little
//! thrust of its own. Fuel follows the power with a part-power penalty
//! (a turbine's specific consumption rises as it is throttled back), so at
//! ground idle it still burns about a third of its full-power flow's worth
//! of the rated figure.
use super::Ambient;

#[derive(Clone, Copy, Debug)]
pub struct TurbineData {
    /// shaft power (W): thermodynamic rating at sea level static, and the torque limit's at the governed revs
    pub power: f64,
    pub limit: f64,
    /// fraction of the available power at flight idle (lever closed)
    pub idle: f64,
    /// seconds for the power to come up from idle to 95% and back down
    pub spool_up: f64,
    pub spool_down: f64,
    /// specific fuel consumption at rated power (kg/J)
    pub psfc: f64,
    /// the exhaust's thrust at rated power, static (N)
    pub jet: f64,
    /// the propeller's governed speed (rad/s)
    pub w_rated: f64,
}

#[derive(Clone, Debug)]
pub struct Turbine {
    pub data: TurbineData,
    /// the power lever's demand as the fuel control has passed it on (0 flight idle .. 1 full)
    pub demand: f64,
    /// lit and running on its own
    pub running: bool,
    /// shaft power now (W)
    pub power: f64,
}

/// What the turbine needs this step.
#[derive(Clone, Copy, Debug)]
pub struct TurbineIn {
    pub throttle: f64,
    pub amb: Ambient,
    /// the propeller's speed (rad/s): the turbine turns with it
    pub w: f64,
    /// fuel reaching it and the ignition on, the starter turning, what damage has left
    pub fuel: bool,
    pub starter: bool,
    pub health: f64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct TurbineOut {
    /// torque at the propeller (N m), fuel flow (kg/s), the exhaust's thrust (N)
    pub torque: f64,
    pub fuel_flow: f64,
    pub jet: f64,
}

impl Turbine {
    pub fn new(data: TurbineData) -> Turbine {
        Turbine { data, demand: 0.0, running: false, power: 0.0 }
    }

    /// The most shaft power it can give in this air at these revs (W).
    pub fn available(&self, amb: &Ambient, w: f64) -> f64 {
        let d = &self.data;
        let thermo = d.power * amb.delta0() / amb.theta0();
        // The torque limit is a power limit only at the governed revs.
        let torque = d.limit * (w / d.w_rated).clamp(0.0, 1.0);
        // Below about 60% revs the compressor cannot feed it.
        let speed = super::smooth(0.25, 0.65, w / d.w_rated);
        thermo.min(torque.max(0.0)) * speed
    }

    /// One step.
    pub fn step(&mut self, inp: &TurbineIn, dt: f64) -> TurbineOut {
        let d = self.data;
        let frac = inp.w / d.w_rated;
        if !inp.fuel || inp.health <= 0.0 || frac < 0.2 {
            self.running = false;
        } else if !self.running && inp.starter && frac > 0.2 {
            // Lights off once the starter has it turning fast enough.
            self.running = true;
        }
        let want = if self.running { inp.throttle.clamp(0.0, 1.0) } else { 0.0 };
        let tau = if want > self.demand { d.spool_up } else { d.spool_down } / 3.0;
        self.demand = super::lag(self.demand, want, tau, dt);
        let avail = self.available(&inp.amb, inp.w) * inp.health;
        self.power = if self.running { avail * (d.idle + (1.0 - d.idle) * self.demand) } else { 0.0 };
        // The starter turns it up to about 60% revs, its torque fading on the way.
        let crank = if inp.starter && !self.running || inp.starter && frac < 0.6 {
            0.12 * d.limit / d.w_rated * (1.0 - frac / 0.6).max(0.0)
        } else {
            0.0
        };
        let torque = self.power / inp.w.max(0.3 * d.w_rated) + crank;
        let fuel_flow = if self.running { d.psfc * (0.7 * self.power + 0.3 * avail.max(0.0)) } else { 0.0 };
        let jet = d.jet * self.power / d.limit * (1.0 - inp.amb.v / 200.0).max(0.0);
        TurbineOut { torque, fuel_flow, jet }
    }

    /// Running steadily with the lever at `throttle`.
    pub fn settle(&mut self, throttle: f64) {
        self.running = true;
        self.demand = throttle.clamp(0.0, 1.0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn t56() -> Turbine {
        Turbine::new(TurbineData {
            power: 4591.0 * 745.7,
            limit: 4300.0 * 745.7,
            idle: 0.08,
            spool_up: 2.0,
            spool_down: 1.5,
            psfc: 0.5 * 0.45359 / (745.7 * 3600.0),
            jet: 3000.0,
            w_rated: 1020.0 * std::f64::consts::TAU / 60.0,
        })
    }

    #[test]
    fn flat_rated_then_lapses() {
        let t = t56();
        let w = t.data.w_rated;
        let sl = t.available(&Ambient::isa(0.0, 0.0, 0.0), w) / 745.7;
        let k5 = t.available(&Ambient::isa(1524.0, 0.0, 0.0), w) / 745.7;
        let k20 = t.available(&Ambient::isa(6096.0, 0.0, 140.0), w) / 745.7;
        let hot = t.available(&Ambient::isa(0.0, 30.0, 0.0), w) / 745.7;
        println!("T56: {sl:.0} shp at sea level, {k5:.0} at 5,000 ft, {k20:.0} at 20,000 ft and 270 kt, {hot:.0} on an ISA+30 day");
        assert!((sl - 4300.0).abs() < 1.0);
        assert!(k5 < 4300.0 && k5 > 3700.0);
        assert!(k20 > 2300.0 && k20 < 3000.0);
        assert!(hot < 4300.0 && hot > 3800.0);
    }

    #[test]
    fn answers_in_seconds_and_burns_at_idle() {
        let mut t = t56();
        let amb = Ambient::isa(0.0, 0.0, 0.0);
        let w = t.data.w_rated;
        let mut inp = TurbineIn { throttle: 0.0, amb, w, fuel: true, starter: true, health: 1.0 };
        t.step(&inp, 0.01);
        inp.starter = false;
        let idle = t.step(&inp, 0.01);
        let lbh = |o: TurbineOut| o.fuel_flow * 3600.0 / 0.45359;
        inp.throttle = 1.0;
        let mut s = 0.0;
        while t.power < 0.9 * t.data.limit {
            t.step(&inp, 0.01);
            s += 0.01;
        }
        let full = t.step(&inp, 0.01);
        println!("idle {:.0} lb/h, full {:.0} lb/h, flight idle to 90% power in {s:.1} s", lbh(idle), lbh(full));
        assert!(lbh(idle) > 600.0 && lbh(idle) < 900.0);
        assert!(lbh(full) > 1900.0 && lbh(full) < 2300.0);
        assert!(s > 0.8 && s < 2.5, "{s}");
    }
}
