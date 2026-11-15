//! Tunable settings, with `name=value` overrides from the command line.

/// Every numeric setting of the aligner.
#[derive(Clone, Debug)]
pub struct Params {
    /// Temperature of the substitution odds: `2^(score / (2 * temp))`.
    pub temp: f32,
    pub d1: f32,
    pub e1: f32,
    pub d2: f32,
    pub e2: f32,
    pub t_open: f32,
    pub t_ext: f32,
    /// Posterior entries below this value are dropped.
    pub cutoff: f32,
    /// At most this many posterior entries are kept per residue and pair.
    pub row_cap: usize,
    /// Number of consistency rounds.
    pub rounds: usize,
    /// Weight multiplier of the direct term in the consistency transformation.
    pub direct: f32,
    /// Factors below this value are skipped in consistency products.
    pub factor_cutoff: f32,
    /// Floor of the tree-based sequence weights; a negative value turns weights off.
    pub weight_floor: f32,
    /// Guide-tree distance: 0 = 1 - mass / min length, 1 = 1 - sum(P^2) / sum(P).
    pub dist_kind: usize,
    /// Minimum column support for a match in the progressive stage.
    pub min_support: f32,
    /// Largest input that is aligned with all pairs; larger inputs use a core
    /// of this many sequences and add the rest.
    pub core_max: usize,
    /// Core selection: 0 = evenly spaced in input order, 1 = farthest-first.
    pub core_pick: usize,
    /// Number of nearest core sequences an added sequence is aligned with.
    pub add_hubs: usize,
    /// Coverage-weighted consistency (see `consistency::Relax::abstain`).
    pub abstain: bool,
    /// Multiplier of the embedding match logit.
    pub emb_gain: f32,
    /// Constant added to the embedding match logit.
    pub emb_shift: f32,
    /// Weight of the substitution-matrix log-odds added to embedding logits.
    pub sub_mix: f32,
    /// Print stage timings to stderr.
    pub verbose: bool,
}

impl Default for Params {
    fn default() -> Self {
        Self {
            temp: 1.0,
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 0.2,
            t_ext: 0.995,
            cutoff: 0.01,
            row_cap: 10,
            rounds: 2,
            direct: 2.0,
            factor_cutoff: 0.0,
            weight_floor: 0.02,
            dist_kind: 0,
            min_support: 0.0,
            core_max: 160,
            core_pick: 0,
            add_hubs: 12,
            abstain: true,
            emb_gain: 1.0,
            emb_shift: 0.0,
            sub_mix: 0.0,
            verbose: false,
        }
    }
}

impl Params {
    /// Apply one `name=value` override.
    pub fn set(&mut self, assignment: &str) -> Result<(), String> {
        let (name, value) = assignment
            .split_once('=')
            .ok_or_else(|| format!("expected name=value, got {assignment:?}"))?;
        let number: f64 =
            value.parse().map_err(|_| format!("{name}: {value:?} is not a number"))?;
        match name {
            "temp" => self.temp = number as f32,
            "d1" => self.d1 = number as f32,
            "e1" => self.e1 = number as f32,
            "d2" => self.d2 = number as f32,
            "e2" => self.e2 = number as f32,
            "t_open" => self.t_open = number as f32,
            "t_ext" => self.t_ext = number as f32,
            "cutoff" => self.cutoff = number as f32,
            "row_cap" => self.row_cap = number as usize,
            "rounds" => self.rounds = number as usize,
            "direct" => self.direct = number as f32,
            "factor_cutoff" => self.factor_cutoff = number as f32,
            "weight_floor" => self.weight_floor = number as f32,
            "dist_kind" => self.dist_kind = number as usize,
            "min_support" => self.min_support = number as f32,
            "core_max" => self.core_max = number as usize,
            "core_pick" => self.core_pick = number as usize,
            "add_hubs" => self.add_hubs = number as usize,
            "abstain" => self.abstain = number != 0.0,
            "emb_gain" => self.emb_gain = number as f32,
            "emb_shift" => self.emb_shift = number as f32,
            "sub_mix" => self.sub_mix = number as f32,
            "verbose" => self.verbose = number != 0.0,
            _ => return Err(format!("unknown setting {name:?}")),
        }
        Ok(())
    }
}
