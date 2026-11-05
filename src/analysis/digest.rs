/// Fragmento entre dos cortes. `start` y `end` son límites entre bases (base 0):
/// el fragmento contiene las bases start..end. En circulares, `end <= start` indica
/// que el fragmento cruza el origen.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Fragment {
    pub start: usize,
    pub end: usize,
    pub len: usize,
}

/// Fragmentos resultantes de cortar en las posiciones dadas (cortes de la hebra superior).
/// Lineal: N cortes dan N+1 fragmentos. Circular: N cortes dan N fragmentos
/// (sin cortes, la molécula entera).
pub fn fragments(seq_len: usize, circular: bool, cuts: &[usize]) -> Vec<Fragment> {
    if seq_len == 0 {
        return Vec::new();
    }

    if circular {
        let mut c: Vec<usize> = cuts.iter().map(|&x| x % seq_len).collect();
        c.sort_unstable();
        c.dedup();
        if c.is_empty() {
            return vec![Fragment {
                start: 0,
                end: seq_len,
                len: seq_len,
            }];
        }
        let n = c.len();
        (0..n)
            .map(|i| {
                let cur = c[i];
                let next = c[(i + 1) % n];
                let len = if next > cur {
                    next - cur
                } else {
                    next + seq_len - cur
                };
                Fragment {
                    start: cur,
                    end: next,
                    len,
                }
            })
            .collect()
    } else {
        let mut c: Vec<usize> = cuts
            .iter()
            .copied()
            .filter(|&x| x > 0 && x < seq_len)
            .collect();
        c.sort_unstable();
        c.dedup();

        let mut bounds = Vec::with_capacity(c.len() + 2);
        bounds.push(0);
        bounds.extend(c);
        bounds.push(seq_len);
        bounds
            .windows(2)
            .map(|w| Fragment {
                start: w[0],
                end: w[1],
                len: w[1] - w[0],
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lens(f: &[Fragment]) -> Vec<usize> {
        f.iter().map(|x| x.len).collect()
    }

    #[test]
    fn linear() {
        assert_eq!(lens(&fragments(100, false, &[30, 70])), vec![30, 40, 30]);
        assert_eq!(lens(&fragments(100, false, &[])), vec![100]);
        assert_eq!(lens(&fragments(100, false, &[0, 100])), vec![100]);
        assert_eq!(
            lens(&fragments(100, false, &[70, 30, 30])),
            vec![30, 40, 30]
        );
    }

    #[test]
    fn circular() {
        let f = fragments(100, true, &[30, 70]);
        assert_eq!(lens(&f), vec![40, 60]);
        assert_eq!((f[1].start, f[1].end), (70, 30)); // cruza el origen

        assert_eq!(lens(&fragments(100, true, &[30])), vec![100]);
        assert_eq!(lens(&fragments(100, true, &[])), vec![100]);
    }

    #[test]
    fn sizes_add_up() {
        for circular in [false, true] {
            let f = fragments(1234, circular, &[10, 400, 400, 999]);
            assert_eq!(f.iter().map(|x| x.len).sum::<usize>(), 1234);
        }
    }
}
