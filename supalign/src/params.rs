//! Tunable settings, with `name=value` overrides from the command line.

/// Every numeric setting of the aligner.
#[derive(Clone, Debug)]
pub struct Params {
    /// Temperature of the substitution odds: `2^(score / (2 * temp))`.
    pub temp: f32,
    /// Temperature of a second pair model on the Gonnet PAM 250 matrix. It is
    /// used without embeddings for the pairs of a core alignment: the
    /// posteriors of both models are combined by their root mean square.
    /// 0 = off.
    pub gonnet_temp: f32,
    pub d1: f32,
    pub e1: f32,
    pub d2: f32,
    pub e2: f32,
    pub t_open: f32,
    pub t_ext: f32,
    pub t_long: f32,
    pub t_long_ext: f32,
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
    /// Largest number of third sequences per pair in consistency (0 = all).
    pub witness_cap: usize,
    /// Floor of the tree-based sequence weights; a negative value turns weights off.
    pub weight_floor: f32,
    /// Guide-tree distance: 0 = 1 - mass / min length, 1 = 1 - sum(P^2) / sum(P).
    pub dist_kind: usize,
    /// Refinement passes over all tree edges after the progressive stage.
    pub refine: usize,
    /// Minimum column support for a match in the progressive stage.
    pub min_support: f32,
    /// Largest input that is aligned as a whole, with all pairs. A larger
    /// input is aligned as a core plus added sequences.
    pub whole_max: usize,
    /// Number of core sequences of a larger input.
    pub core_max: usize,
    /// Flank settings (`t_ext`, `t_long`) for a larger input, whose sequences
    /// are more often full-length proteins with unaligned ends.
    pub large_t_ext: f32,
    pub large_t_long: f32,
    /// Core selection, never by input order: 1 = farthest-first, 2 =
    /// representatives (greedy facility location), 0 = farthest-first with
    /// embeddings and representatives without.
    pub core_pick: usize,
    /// Number of nearest core sequences an added sequence is aligned with.
    pub add_hubs: usize,
    /// Coverage-weighted consistency (see `consistency::Relax::abstain`).
    pub abstain: bool,
    /// Vote share of a third sequence that lacks the region (see
    /// `consistency::Relax::absent_vote`), for inputs aligned as a whole.
    pub absent_vote: f32,
    /// The same for the core of a large input, whose sequences are chosen to
    /// be far apart and often lack regions.
    pub core_absent_vote: f32,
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
            gonnet_temp: 0.8,
            d1: 0.012,
            e1: 0.397,
            d2: 0.008,
            e2: 0.899,
            t_open: 0.2,
            t_ext: 0.9,
            t_long: 0.01,
            t_long_ext: 0.999,
            cutoff: 0.01,
            row_cap: 10,
            rounds: 2,
            direct: 2.0,
            factor_cutoff: 0.03,
            witness_cap: 64,
            weight_floor: 0.02,
            dist_kind: 1,
            refine: 0,
            min_support: 0.0,
            whole_max: 150,
            core_max: 24,
            large_t_ext: 0.995,
            large_t_long: 0.0,
            core_pick: 0,
            add_hubs: 14,
            abstain: true,
            absent_vote: 1.0,
            core_absent_vote: 0.0,
            emb_gain: 1.0,
            emb_shift: 0.0,
            sub_mix: 0.0,
            verbose: false,
        }
    }
}

impl Params {
    /// Switch the pair-model settings to the values fitted for learned residue
    /// embeddings (fit on held-out CATH pairs with the teacher embeddings; a
    /// model file can override them with its own `.params` file).
    pub fn use_embedding_defaults(&mut self) {
        self.emb_gain = 0.33327;
        self.emb_shift = -0.83949;
        self.d1 = 0.060135;
        self.e1 = 0.63823;
        self.d2 = 0.0075779;
        self.e2 = 0.995;
        self.sub_mix = 0.51004;
        // Chosen on the dev split with teacher embeddings: cheap flanks for
        // every input, whole-input alignment up to 64 sequences, then a core
        // of 64 chosen farthest-first and 24 core sequences per added one.
        self.t_ext = 0.995;
        self.t_long = 0.0;
        self.whole_max = 64;
        self.core_max = 64;
        self.add_hubs = 24;
    }

    /// Trade accuracy on families of more than 24 sequences for speed: a
    /// smaller core and fewer core sequences per added sequence.
    pub fn use_fast_preset(&mut self) {
        self.gonnet_temp = 0.0;
        self.whole_max = 24;
        self.core_max = 24;
        self.add_hubs = 8;
    }

    /// Check that the settings are usable; call after all overrides.
    pub fn validate(&self) -> Result<(), String> {
        let probability = |name: &str, value: f32| {
            if value > 0.0 && value < 1.0 {
                Ok(())
            } else {
                Err(format!("{name} must be between 0 and 1, got {value}"))
            }
        };
        probability("d1", self.d1)?;
        probability("d2", self.d2)?;
        probability("e1", self.e1)?;
        probability("e2", self.e2)?;
        if 2.0 * (self.d1 + self.d2) >= 1.0 {
            return Err("2 * (d1 + d2) must be below 1".to_string());
        }
        // The lower bounds of t_open, temp and the upper bound of sub_mix keep
        // every emission odds and flank weight far inside the single-precision
        // range (see `pairhmm::EMISSION_RANGE`).
        if !(self.t_open >= 1e-6 && self.t_open <= 1.0) {
            return Err(format!("t_open must be in [1e-6, 1], got {}", self.t_open));
        }
        let extensions = [
            ("t_ext", self.t_ext),
            ("t_long_ext", self.t_long_ext),
            ("large_t_ext", self.large_t_ext),
        ];
        for (name, value) in extensions {
            if !(value > 0.0 && value <= 1.0) {
                return Err(format!("{name} must be in (0, 1], got {value}"));
            }
        }
        for (name, value) in [("t_long", self.t_long), ("large_t_long", self.large_t_long)] {
            if !(0.0..=1.0).contains(&value) {
                return Err(format!("{name} must be in [0, 1], got {value}"));
            }
        }
        if !(self.temp >= 0.25 && (0.0..=4.0).contains(&self.sub_mix)) {
            return Err("temp must be at least 0.25 and sub_mix in [0, 4]".to_string());
        }
        if self.gonnet_temp != 0.0 && !(self.gonnet_temp >= 0.25 && self.gonnet_temp.is_finite()) {
            return Err("gonnet_temp must be 0 (off) or at least 0.25".to_string());
        }
        if !(self.cutoff > 0.0 && self.cutoff < 1.0) {
            return Err(format!(
                "cutoff must be between 0 and 1, got {}",
                self.cutoff
            ));
        }
        if self.whole_max < 2 || self.core_max < 2 || self.add_hubs < 1 || self.row_cap < 1 {
            return Err(
                "whole_max and core_max must be at least 2; add_hubs and row_cap at least 1"
                    .to_string(),
            );
        }
        for value in [self.absent_vote, self.core_absent_vote] {
            if !(0.0..=1.0).contains(&value) {
                return Err(format!("absent votes must be in [0, 1], got {value}"));
            }
        }
        if self.core_pick > 2 || self.dist_kind > 1 {
            return Err("core_pick must be 0, 1 or 2 and dist_kind 0 or 1".to_string());
        }
        // A value can be finite as typed and infinite in single precision.
        let stored = [
            ("temp", self.temp),
            ("direct", self.direct),
            ("factor_cutoff", self.factor_cutoff),
            ("weight_floor", self.weight_floor),
            ("min_support", self.min_support),
            ("emb_gain", self.emb_gain),
            ("emb_shift", self.emb_shift),
            ("sub_mix", self.sub_mix),
        ];
        for (name, value) in stored {
            if !value.is_finite() {
                return Err(format!("{name} is out of range"));
            }
        }
        // The direct term keeps every consistency denominator positive.
        if self.direct <= 0.0 {
            return Err(format!("direct must be positive, got {}", self.direct));
        }
        if !(0.0..1.0).contains(&self.factor_cutoff) || self.min_support < 0.0 {
            return Err("factor_cutoff must be in [0, 1) and min_support not negative".to_string());
        }
        Ok(())
    }

    /// Apply a settings file: one `name=value` per line; `#` starts a comment.
    pub fn apply_file(&mut self, text: &str) -> Result<(), String> {
        for line in text.lines() {
            let line = line.split('#').next().unwrap_or("").trim();
            if !line.is_empty() {
                self.set(line)?;
            }
        }
        Ok(())
    }

    /// Apply one `name=value` override.
    pub fn set(&mut self, assignment: &str) -> Result<(), String> {
        let (name, value) = assignment
            .split_once('=')
            .ok_or_else(|| format!("expected name=value, got {assignment:?}"))?;
        let number: f64 = value
            .parse()
            .map_err(|_| format!("{name}: {value:?} is not a number"))?;
        if !number.is_finite() {
            return Err(format!("{name}: {value:?} is not a finite number"));
        }
        match name {
            "temp" => self.temp = number as f32,
            "gonnet_temp" => self.gonnet_temp = number as f32,
            "d1" => self.d1 = number as f32,
            "e1" => self.e1 = number as f32,
            "d2" => self.d2 = number as f32,
            "e2" => self.e2 = number as f32,
            "t_open" => self.t_open = number as f32,
            "t_ext" => self.t_ext = number as f32,
            "t_long" => self.t_long = number as f32,
            "t_long_ext" => self.t_long_ext = number as f32,
            "cutoff" => self.cutoff = number as f32,
            "row_cap" => self.row_cap = number as usize,
            "rounds" => self.rounds = number as usize,
            "direct" => self.direct = number as f32,
            "factor_cutoff" => self.factor_cutoff = number as f32,
            "witness_cap" => self.witness_cap = number as usize,
            "weight_floor" => self.weight_floor = number as f32,
            "dist_kind" => self.dist_kind = number as usize,
            "refine" => self.refine = number as usize,
            "min_support" => self.min_support = number as f32,
            "whole_max" => self.whole_max = number as usize,
            "core_max" => self.core_max = number as usize,
            "large_t_ext" => self.large_t_ext = number as f32,
            "large_t_long" => self.large_t_long = number as f32,
            "core_pick" => self.core_pick = number as usize,
            "add_hubs" => self.add_hubs = number as usize,
            "abstain" => self.abstain = number != 0.0,
            "absent_vote" => self.absent_vote = number as f32,
            "core_absent_vote" => self.core_absent_vote = number as f32,
            "emb_gain" => self.emb_gain = number as f32,
            "emb_shift" => self.emb_shift = number as f32,
            "sub_mix" => self.sub_mix = number as f32,
            "verbose" => self.verbose = number != 0.0,
            _ => return Err(format!("unknown setting {name:?}")),
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_and_presets_are_valid_and_bad_settings_are_rejected() {
        let mut params = Params::default();
        assert!(params.validate().is_ok());
        params.use_embedding_defaults();
        params.use_fast_preset();
        assert!(params.validate().is_ok());
        assert!(params.set("core_max=nan").is_err());
        assert!(params.set("unknown=1").is_err());
        params.set("core_max=0").unwrap();
        assert!(params.validate().is_err());
        let mut params = Params::default();
        params.apply_file("# comment\nd1=0.6\n").unwrap();
        assert!(params.validate().is_err());
        // Values that would make a consistency denominator zero, or that
        // are infinite once stored in single precision.
        let out_of_range = ["t_open=1e-30", "temp=0.01", "sub_mix=50"];
        for bad in ["direct=-1", "direct=0", "emb_gain=1e100", "factor_cutoff=1"]
            .into_iter()
            .chain(out_of_range)
        {
            let mut params = Params::default();
            params.set(bad).unwrap();
            assert!(params.validate().is_err(), "{bad} accepted");
        }
    }
}
