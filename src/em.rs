//! The EM that shares reads between the loci or transcripts they fit (rustle copies: em-label; rustle gtf-tpm, sample-counts).
use rayon::prelude::*;

/// One entry per class of reads and item it fits, class after class.
#[derive(Default)]
pub struct Classes {
    blocks: Vec<Vec<usize>>, // sizes of the classes, in blocks of about 8,000 entries: the threads' work
    item: Vec<usize>,
    weight: Vec<f64>,
    reads: Vec<f64>,
    alone: Vec<f64>, // the entry's reads while no item of its class has any
}

impl Classes {
    /// A class of `reads` reads: (item, weight, its reads while every item of the class is at 0) per item.
    pub fn push(&mut self, reads: f64, entries: impl Iterator<Item = (usize, f64, f64)>) {
        if self.blocks.last().is_none_or(|b| b.iter().sum::<usize>() >= 8192) {
            self.blocks.push(Vec::new());
        }
        let from = self.item.len();
        for (i, w, a) in entries {
            self.item.push(i);
            self.weight.push(w);
            self.reads.push(reads);
            self.alone.push(a);
        }
        self.blocks.last_mut().unwrap().push(self.item.len() - from);
    }

    /// `placed` + the classes' reads per item, shared by `share(reads, item's reads, weight, sum over the class of reads x weight)`, until no
    /// item moves by `tol` or more or `rounds` are done -> (reads per item, rounds, last step).
    ///
    /// A round has two halves, each spread over the threads: every entry's reads from its class, then every item's sum over its entries.
    /// Within a class and within an item the additions keep the entries' order, so the numbers are those of one plain loop, to the bit.
    /// Leaving out classes whose items did not move gives the same numbers in 4 to 6 times the time (measured, row 2700): few come to rest.
    pub fn run(&self, placed: &[f64], rounds: usize, tol: f64, share: impl Fn(f64, f64, f64, f64) -> f64 + Sync) -> (Vec<f64>, usize, f64) {
        let mut of: Vec<Vec<u32>> = vec![Vec::new(); placed.len()];
        self.item.iter().enumerate().for_each(|(e, i)| of[*i].push(e as u32));
        let add_up = |part: &[f64]| -> Vec<f64> { placed.par_iter().zip(&of).with_min_len(64).map(|(p, e)| p + e.iter().fold(0.0, |s, i| s + part[*i as usize])).collect() };
        let mut part = self.alone.clone();
        let mut theta = add_up(&part);
        let (mut r, mut d) = (0, 0.0);
        while r < rounds {
            r += 1;
            let mut jobs = Vec::with_capacity(self.blocks.len());
            let (mut left, mut from) = (&mut part[..], 0);
            for b in &self.blocks {
                let (now, rest) = left.split_at_mut(b.iter().sum());
                let n = now.len();
                jobs.push((b, from, now));
                (from, left) = (from + n, rest);
            }
            jobs.into_par_iter().for_each(|(sizes, from, out)| {
                let mut a = 0;
                for n in sizes {
                    let e = from + a..from + a + n;
                    let z = e.clone().fold(0.0, |s, i| s + theta[self.item[i]] * self.weight[i]);
                    for (o, i) in out[a..a + n].iter_mut().zip(e) {
                        *o = if z > 0.0 { share(self.reads[i], theta[self.item[i]], self.weight[i], z) } else { self.alone[i] };
                    }
                    a += n;
                }
            });
            let new = add_up(&part);
            d = new.iter().zip(&theta).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            theta = new;
            if d < tol {
                break;
            }
        }
        (theta, r, d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// against the plain loop, bit for bit
    #[test]
    fn the_threads_give_the_numbers_of_one_loop() {
        let mut rng = crate::test_rng::SplitMix64(7);
        let mut pick = |n: u64| (rng.next_u64() % n) as usize;
        let classes: Vec<(f64, Vec<(usize, f64)>)> = (0..6000).map(|_| (1.0 + pick(9) as f64, { let a = pick(280); (0..1 + pick(12)).map(|k| (a + k, 1.0 / (1 + pick(50)) as f64)).collect() })).collect();
        let placed: Vec<f64> = (0..300).map(|_| if pick(3) == 0 { 0.0 } else { pick(20) as f64 }).collect();
        let mut c = Classes::default();
        classes.iter().for_each(|(n, k)| c.push(*n, k.iter().map(|x| (x.0, x.1, n / k.len() as f64))));
        let (got, r, _) = c.run(&placed, 40, 1e-9, |n, t, w, z| n * t * w / z);
        let mut theta = placed.clone();
        let mut add = vec![0.0; 300];
        classes.iter().for_each(|(n, k)| k.iter().for_each(|x| add[x.0] += n / k.len() as f64));
        theta.iter_mut().zip(&add).for_each(|(t, a)| *t += a);
        for _ in 0..r {
            let mut add = vec![0.0; 300];
            for (n, k) in &classes {
                let z: f64 = k.iter().fold(0.0, |s, x| s + theta[x.0] * x.1);
                k.iter().for_each(|x| add[x.0] += if z > 0.0 { n * theta[x.0] * x.1 / z } else { n / k.len() as f64 });
            }
            theta = placed.iter().zip(&add).map(|(p, a)| p + a).collect();
        }
        assert_eq!(got.iter().map(|x| x.to_bits()).collect::<Vec<_>>(), theta.iter().map(|x| x.to_bits()).collect::<Vec<_>>());
    }
}
