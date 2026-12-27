//! The two plots of `rustle usage`, as SVG (until 2026-12-26 tools/usage_plot.py with matplotlib, the one step that ran Python).
use super::stats::{self, die};
use anyhow::Result;
use std::fmt::Write as _;

/// a call, as in `stats`
const FDR: f64 = 0.05;
const MIN_DIFF: f64 = 0.1;
/// matplotlib's tab20
const COLORS: [&str; 20] = [
    "#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2", "#7f7f7f", "#c7c7c7", "#bcbd22",
    "#dbdb8d", "#17becf", "#9edae5",
];

fn read_tsv(path: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let t = rustle::read_text(path)?;
    let mut l = t.lines().map(|l| l.split('\t').map(str::to_string).collect::<Vec<_>>());
    Ok((l.next().unwrap_or_default(), l.collect()))
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

/// The drawing: a plot area of `w` x `h` with room for the axes, and `right` beside it.
struct Svg {
    body: String,
    w: f64,
    h: f64,
    right: f64,
}

impl Svg {
    const LEFT: f64 = 56.0;
    const TOP: f64 = 28.0;

    fn text(&mut self, x: f64, y: f64, anchor: &str, more: &str, s: &str) {
        let _ = writeln!(self.body, "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\"{more}>{}</text>", esc(s));
    }

    fn line(&mut self, [x1, y1, x2, y2]: [f64; 4], color: &str) {
        let _ = writeln!(self.body, "<path d=\"M{x1:.1} {y1:.1}L{x2:.1} {y2:.1}\" stroke=\"{color}\"/>");
    }

    fn axes(&mut self, ylabel: &str) {
        let (l, t, r, b) = (Self::LEFT, Self::TOP, Self::LEFT + self.w, Self::TOP + self.h);
        self.line([l, t, l, b], "#000");
        self.line([l, b, r, b], "#000");
        let mid = (t + b) / 2.0;
        self.text(14.0, mid, "middle", &format!(" transform=\"rotate(-90 14 {mid:.1})\""), ylabel);
    }

    fn save(self, path: &str) -> Result<()> {
        let (w, h) = (Self::LEFT + self.w + self.right, Self::TOP + self.h + 48.0);
        let head = format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" font-family=\"sans-serif\" font-size=\"11\">\n<rect width=\"100%\" height=\"100%\" fill=\"#fff\"/>\n");
        rustle::put_file(path, &format!("{head}{}</svg>\n", self.body))
    }
}

/// About five round steps from `a` to `b`.
fn ticks(a: f64, b: f64) -> Vec<f64> {
    let raw = (b - a) / 5.0;
    let ten = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].map(|m| m * ten).into_iter().find(|s| *s >= raw * 0.999).unwrap_or(raw);
    ((a / step).ceil() as i64..=(b / step + 1e-9).floor() as i64).map(|i| i as f64 * step).collect()
}

/// `usage volcano`: usage_diff against -log10 FDR; the units that pass as a call dark. `auto` = the column the calls are read from.
pub fn volcano(result: &str, out: &str, fdr_col: &str) -> Result<()> {
    let (h, rows) = read_tsv(result)?;
    let at = |c: &str| h.iter().position(|x| x == c).unwrap_or_else(|| die(format!("usage volcano: {result} has no column {c}")));
    let value = |r: &Vec<String>, i: usize| r.get(i).and_then(|x| x.parse::<f64>().ok()).filter(|x| !x.is_nan());
    let col = match fdr_col {
        "auto" if rows.iter().any(|r| value(r, at("empirical_FDR")).is_some()) => "empirical_FDR",
        "auto" => "regular_FDR",
        c => c,
    };
    let (q, d) = (at(col), at("usage_diff"));
    let pts: Vec<(f64, f64)> = rows.iter().filter_map(|r| Some((value(r, d)?, value(r, q)?))).collect();
    if pts.is_empty() {
        println!("no plot {out}: no value in column {col} of {result}");
        return Ok(());
    }
    let mut s = Svg { body: String::new(), w: 300.0, h: 250.0, right: 90.0 };
    let up = |q: f64| -q.max(1e-300).log10();
    let xm = pts.iter().fold(2.0 * MIN_DIFF, |m, p| m.max(p.0.abs())) * 1.05;
    let ym = pts.iter().fold(up(FDR), |m, p| m.max(up(p.1))) * 1.05;
    let x = |v: f64| Svg::LEFT + (v + xm) / (2.0 * xm) * 300.0;
    let y = |v: f64| Svg::TOP + (1.0 - v / ym) * 250.0;
    s.line([x(-xm), y(up(FDR)), x(xm), y(up(FDR))], "#d5d4ce");
    [-MIN_DIFF, MIN_DIFF].iter().for_each(|v| s.line([x(*v), y(0.0), x(*v), y(ym)], "#d5d4ce"));
    for (row, (pass, color, label)) in [(false, "#bdbcb6", "other"), (true, "#0b0b0b", "pass")].into_iter().enumerate() {
        let sel: Vec<_> = pts.iter().filter(|p| (p.1 <= FDR && p.0.abs() >= MIN_DIFF) == pass).collect();
        let dots: String = sel.iter().map(|p| format!("M{:.1} {:.1}h0", x(p.0), y(up(p.1)))).collect();
        let _ = writeln!(s.body, "<path d=\"{dots}\" stroke=\"{color}\" stroke-width=\"2.5\" stroke-linecap=\"round\"/>");
        s.text(Svg::LEFT + 310.0, Svg::TOP + 12.0 + 15.0 * row as f64, "start", &format!(" fill=\"{color}\""), &format!("{label} ({})", sel.len()));
    }
    s.axes(&format!("-log10 {col}"));
    let base = Svg::TOP + 250.0;
    ticks(-xm, xm).into_iter().for_each(|v| s.text(x(v), base + 15.0, "middle", "", &rustle::py_g(v, 3)));
    ticks(0.0, ym).into_iter().for_each(|v| s.text(Svg::LEFT - 5.0, y(v) + 4.0, "end", "", &rustle::py_g(v, 3)));
    s.text(Svg::LEFT + 150.0, base + 34.0, "middle", "", "usage difference");
    s.save(out)
}

/// `usage bars`: one gene's units as shares of its reads per library, the libraries grouped by condition.
pub fn bars(table: &str, design: &str, gene: &str, out: &str) -> Result<()> {
    let (h, all) = read_tsv(table)?;
    let rows: Vec<&Vec<String>> = all.iter().filter(|r| r.get(1).is_some_and(|g| g == gene)).collect();
    if rows.is_empty() || h.len() < 3 {
        die(format!("usage bars: {gene} is not a gene of {table}"));
    }
    let cond: std::collections::HashMap<String, String> = stats::design_rows(design).into_iter().skip(1).filter(|r| r.len() > 1).map(|r| (r[0].clone(), r[1].clone())).collect();
    let names: Vec<(&str, &str)> = h[2..].iter().map(|n| (n.as_str(), cond.get(n).map_or("?", String::as_str))).collect();
    let mut order: Vec<usize> = (0..names.len()).collect();
    order.sort_by_key(|&j| names.iter().position(|n| n.1 == names[j].1)); // conditions as they first come
    let count = |r: &Vec<String>, j: usize| r.get(j + 2).and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
    let name_len = names.iter().map(|n| n.0.chars().count().max(n.1.chars().count())).max().unwrap_or(0);
    let bar = (5.5 * name_len as f64 + 6.0).max(30.0); // room for the names under the bars
    let longest = rows.iter().map(|r| r[0].chars().count()).max().unwrap_or(0);
    let mut s = Svg { body: String::new(), w: bar * names.len() as f64, h: 220.0, right: 34.0 + 6.5 * longest as f64 };
    for (i, &j) in order.iter().enumerate() {
        let total: f64 = rows.iter().map(|r| count(r, j)).sum();
        let (left, mut top) = (Svg::LEFT + bar * i as f64 + 4.0, Svg::TOP + 220.0);
        for (k, r) in rows.iter().enumerate().filter(|_| total > 0.0) {
            let high = count(r, j) / total * 220.0;
            top -= high;
            let _ = writeln!(s.body, "<rect x=\"{left:.1}\" y=\"{top:.1}\" width=\"{:.1}\" height=\"{high:.1}\" fill=\"{}\"/>", bar - 8.0, COLORS[k % 20]);
        }
        let mid = left + bar / 2.0 - 4.0;
        s.text(mid, Svg::TOP + 235.0, "middle", " font-size=\"9\"", names[j].0);
        s.text(mid, Svg::TOP + 247.0, "middle", " font-size=\"9\"", names[j].1);
    }
    for (k, r) in rows.iter().enumerate() {
        let (x, y) = (Svg::LEFT + s.w + 10.0, Svg::TOP + 10.0 + 14.0 * k as f64);
        let _ = writeln!(s.body, "<rect x=\"{x:.1}\" y=\"{:.1}\" width=\"9\" height=\"9\" fill=\"{}\"/>", y - 8.0, COLORS[k % 20]);
        s.text(x + 14.0, y, "start", "", &r[0]);
    }
    s.axes("usage (share of the gene's reads)");
    ticks(0.0, 1.0).into_iter().for_each(|v| s.text(Svg::LEFT - 5.0, Svg::TOP + (1.0 - v) * 220.0 + 4.0, "end", "", &rustle::py_g(v, 3)));
    let mid = Svg::LEFT + s.w / 2.0;
    s.text(mid, 16.0, "middle", "", gene);
    s.save(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plots_hold_every_point_and_bar() {
        let d = tempfile::tempdir().unwrap();
        let p = |n: &str| d.path().join(n).to_string_lossy().into_owned();
        std::fs::write(p("r.tsv"), "id\tusage_diff\tregular_FDR\tempirical_FDR\na\t0.3\t0.001\tnan\nb\t-0.05\t0.001\tnan\nc\t0.2\t0\tnan\nd\t0.4\tnan\tnan\n").unwrap();
        volcano(&p("r.tsv"), &p("v.svg"), "auto").unwrap();
        let v = std::fs::read_to_string(p("v.svg")).unwrap();
        assert!(v.contains("other (1)") && v.contains("pass (2)") && v.contains("-log10 regular_FDR") && !v.contains("NaN") && !v.contains("inf"), "{v}");
        std::fs::write(p("t.tsv"), "transcript_id\tgene_id\ts1\ts2\nt<1\tg\t3\t0\nt2\tg\t1\t0\nx\th\t5\t5\n").unwrap();
        std::fs::write(p("d.tsv"), "sample condition\ns1 A\ns2 B\n").unwrap();
        bars(&p("t.tsv"), &p("d.tsv"), "g", &p("b.svg")).unwrap();
        let b = std::fs::read_to_string(p("b.svg")).unwrap();
        assert!(b.contains("height=\"165.0\"") && b.contains("height=\"55.0\"") && b.contains("t&lt;1") && !b.contains(">x<"), "{b}"); // s2 has no read: no bar
        assert_eq!((ticks(0.0, 1.0).len(), ticks(-0.21, 0.21)), (6, vec![-0.2, -0.1, 0.0, 0.1, 0.2]));
    }
}
