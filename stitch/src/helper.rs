//! Port of `Structs/HelperFunctionality.cs` (the parts used by the core) plus .NET behaviour
//! that has to be reproduced exactly: `List<T>.Sort` (introsort) and number formatting.

use std::cmp::Ordering;

// ---------------------------------------------------------------------------------------------
// .NET `List<T>.Sort(Comparison<T>)` = ArraySortHelper<T>.IntrospectiveSort (unstable).
// Transcribed from dotnet/runtime (ArraySortHelper.cs, generic Comparison path).
// ---------------------------------------------------------------------------------------------

const INTROSORT_SIZE_THRESHOLD: usize = 16;

/// Sorts `keys` exactly like .NET `List<T>.Sort(comparison)` does, including the order of equal elements.
pub fn dotnet_sort<T: Clone, F: FnMut(&T, &T) -> Ordering>(keys: &mut [T], mut cmp: F) {
    if keys.len() > 1 {
        let depth = 2 * ((keys.len() as u32).ilog2() as i32 + 1);
        intro_sort(keys, depth, &mut cmp);
    }
}

fn intro_sort<T: Clone, F: FnMut(&T, &T) -> Ordering>(
    keys: &mut [T],
    mut depth_limit: i32,
    cmp: &mut F,
) {
    let mut partition_size = keys.len();
    while partition_size > 1 {
        if partition_size <= INTROSORT_SIZE_THRESHOLD {
            if partition_size == 2 {
                swap_if_greater(keys, cmp, 0, 1);
                return;
            }
            if partition_size == 3 {
                swap_if_greater(keys, cmp, 0, 1);
                swap_if_greater(keys, cmp, 0, 2);
                swap_if_greater(keys, cmp, 1, 2);
                return;
            }
            insertion_sort(&mut keys[..partition_size], cmp);
            return;
        }
        if depth_limit == 0 {
            heap_sort(&mut keys[..partition_size], cmp);
            return;
        }
        depth_limit -= 1;
        let p = pick_pivot_and_partition(&mut keys[..partition_size], cmp);
        intro_sort(&mut keys[p + 1..partition_size], depth_limit, cmp);
        partition_size = p;
    }
}

fn swap_if_greater<T, F: FnMut(&T, &T) -> Ordering>(
    keys: &mut [T],
    cmp: &mut F,
    i: usize,
    j: usize,
) {
    if cmp(&keys[i], &keys[j]) == Ordering::Greater {
        keys.swap(i, j);
    }
}

fn pick_pivot_and_partition<T: Clone, F: FnMut(&T, &T) -> Ordering>(
    keys: &mut [T],
    cmp: &mut F,
) -> usize {
    let hi = keys.len() - 1;
    let middle = hi >> 1;
    swap_if_greater(keys, cmp, 0, middle);
    swap_if_greater(keys, cmp, 0, hi);
    swap_if_greater(keys, cmp, middle, hi);
    let pivot = keys[middle].clone();
    keys.swap(middle, hi - 1);
    let mut left = 0usize;
    let mut right = hi - 1;
    while left < right {
        loop {
            left += 1;
            if cmp(&keys[left], &pivot) != Ordering::Less {
                break;
            }
        }
        loop {
            right -= 1;
            if cmp(&pivot, &keys[right]) != Ordering::Less {
                break;
            }
        }
        if left >= right {
            break;
        }
        keys.swap(left, right);
    }
    if left != hi - 1 {
        keys.swap(left, hi - 1);
    }
    left
}

fn heap_sort<T: Clone, F: FnMut(&T, &T) -> Ordering>(keys: &mut [T], cmp: &mut F) {
    let n = keys.len();
    let mut i = n >> 1;
    while i >= 1 {
        down_heap(keys, i, n, cmp);
        i -= 1;
    }
    let mut i = n;
    while i > 1 {
        keys.swap(0, i - 1);
        down_heap(keys, 1, i - 1, cmp);
        i -= 1;
    }
}

fn down_heap<T: Clone, F: FnMut(&T, &T) -> Ordering>(
    keys: &mut [T],
    mut i: usize,
    n: usize,
    cmp: &mut F,
) {
    let d = keys[i - 1].clone();
    while i <= n >> 1 {
        let mut child = 2 * i;
        if child < n && cmp(&keys[child - 1], &keys[child]) == Ordering::Less {
            child += 1;
        }
        if cmp(&d, &keys[child - 1]) != Ordering::Less {
            break;
        }
        keys[i - 1] = keys[child - 1].clone();
        i = child;
    }
    keys[i - 1] = d;
}

fn insertion_sort<T: Clone, F: FnMut(&T, &T) -> Ordering>(keys: &mut [T], cmp: &mut F) {
    for i in 0..keys.len().saturating_sub(1) {
        let t = keys[i + 1].clone();
        let mut j = i as isize;
        while j >= 0 && cmp(&t, &keys[j as usize]) == Ordering::Less {
            keys[(j + 1) as usize] = keys[j as usize].clone();
            j -= 1;
        }
        keys[(j + 1) as usize] = t;
    }
}

/// `a.CompareTo(b)` for doubles in .NET (NaN smallest, used by the sorts in the reports).
pub fn cmp_f64(a: f64, b: f64) -> Ordering {
    if a < b {
        Ordering::Less
    } else if a > b {
        Ordering::Greater
    } else if a == b {
        Ordering::Equal
    } else if a.is_nan() {
        if b.is_nan() {
            Ordering::Equal
        } else {
            Ordering::Less
        }
    } else {
        Ordering::Greater
    }
}

// ---------------------------------------------------------------------------------------------
// Number formatting (culture en-GB, set in Program.Main)
// ---------------------------------------------------------------------------------------------

/// `double.ToString()` in .NET Core 3.0+: shortest round-trip digits, scientific notation when the
/// decimal exponent is >= 17 or <= -5 (`1E+17`, `1E-05`; checked against .NET 8).
pub fn fmt_f64(x: f64) -> String {
    if x.is_nan() {
        return "NaN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 {
            "∞".to_string()
        } else {
            "-∞".to_string()
        };
    }
    if x == 0.0 {
        return if x.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }
    // Rust `{:e}` gives the shortest round-trip digits: d.ddddde<exp>
    let s = format!("{:e}", x.abs());
    let (mant, exp) = s.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let mut digits: String = mant.chars().filter(|c| *c != '.').collect();
    let mut exp = exp;
    // Exact ties between two shortest candidates: .NET picks the even digit, Rust rounds up.
    if digits
        .as_bytes()
        .last()
        .is_some_and(|d| (d - b'0') % 2 == 1)
        && digits.len() > 1
    {
        let n = digits.len();
        let probe = format!("{:.*e}", n + 24, x.abs());
        let pd: Vec<u8> = probe
            .split('e')
            .next()
            .unwrap()
            .bytes()
            .filter(|b| b.is_ascii_digit())
            .collect();
        if pd[n - 1] != digits.as_bytes()[n - 1]
            && pd[n] == b'5'
            && pd[n + 1..].iter().all(|d| *d == b'0')
        {
            let (even, e2) = round_significant(x, n);
            let candidate: String = even.iter().map(|d| (b'0' + d) as char).collect();
            let as_str = format!("{}.{}e{}", &candidate[..1], &candidate[1..], e2);
            if as_str.parse::<f64>().ok() == Some(x.abs()) {
                digits = candidate;
                exp = e2;
            }
        }
    }
    let digits = digits.trim_end_matches('0').to_string();
    let digits = if digits.is_empty() {
        "0".to_string()
    } else {
        digits
    };
    let sign = if x < 0.0 { "-" } else { "" };
    if !(-4..17).contains(&exp) {
        let mut out = String::from(sign);
        out.push_str(&digits[..1]);
        if digits.len() > 1 {
            out.push('.');
            out.push_str(&digits[1..]);
        }
        out.push('E');
        out.push(if exp < 0 { '-' } else { '+' });
        out.push_str(&format!("{:02}", exp.abs()));
        out
    } else if exp < 0 {
        format!("{}0.{}{}", sign, "0".repeat((-exp - 1) as usize), digits)
    } else {
        let e = exp as usize;
        if digits.len() > e + 1 {
            format!("{}{}.{}", sign, &digits[..e + 1], &digits[e + 1..])
        } else {
            format!("{}{}{}", sign, digits, "0".repeat(e + 1 - digits.len()))
        }
    }
}

/// `double.ToString("F<n>")`: fixed point on the exact binary value, exact midpoints to even.
pub fn fmt_fixed(x: f64, decimals: usize) -> String {
    if !x.is_finite() {
        return fmt_f64(x);
    }
    // Exact decimal expansion of the double (Rust prints exact digits for large precisions).
    let exact = format!("{:.1100}", x.abs());
    let (int_part, frac) = exact.split_once('.').unwrap();
    let frac = frac.trim_end_matches('0');
    let mut digits: Vec<u8> = int_part.bytes().map(|b| b - b'0').collect();
    let mut kept: Vec<u8> = frac.bytes().take(decimals).map(|b| b - b'0').collect();
    kept.resize(decimals, 0);
    // Exact midpoints round to even (Dragon4 IEEE rule), everything else to nearest.
    let rest = if frac.len() > decimals {
        &frac[decimals..]
    } else {
        ""
    };
    let last_even = kept
        .last()
        .map_or(digits.last().is_none_or(|d| d % 2 == 0), |d| d % 2 == 0);
    let round_up = !rest.is_empty()
        && (rest.as_bytes()[0] > b'5'
            || (rest.as_bytes()[0] == b'5' && (rest.len() > 1 || !last_even)));
    digits.extend_from_slice(&kept);
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, 1);
                break;
            }
            i -= 1;
            if digits[i] == 9 {
                digits[i] = 0;
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let split = digits.len() - decimals;
    let mut out = String::new();
    let is_zero = digits.iter().all(|d| *d == 0);
    if x.is_sign_negative() && !is_zero {
        out.push('-');
    }
    for d in &digits[..split] {
        out.push((b'0' + d) as char);
    }
    if decimals > 0 {
        out.push('.');
        for d in &digits[split..] {
            out.push((b'0' + d) as char);
        }
    }
    out
}

/// `bool.ToString()`
pub fn fmt_bool(b: bool) -> &'static str {
    if b {
        "True"
    } else {
        "False"
    }
}

// ---------------------------------------------------------------------------------------------
// Combinatorics (HelperFunctionality.Variations / Combinations / Permutations)
// ---------------------------------------------------------------------------------------------

/// `Variations()` (pairs): all ordered pairs of *different list objects* (C# reference equality on
/// `List<char>`), i.e. all index pairs i != j.
pub fn variations_pairs<T: Clone>(data: &[T]) -> Vec<(T, T)> {
    let mut out = Vec::new();
    for (i, a) in data.iter().enumerate() {
        for (j, b) in data.iter().enumerate() {
            if i != j {
                out.push((a.clone(), b.clone()));
            }
        }
    }
    out
}

/// `Variations(len)`: all ordered selections with repetition.
pub fn variations<T: Clone>(data: &[T], len: usize) -> Vec<Vec<T>> {
    let mut sets: Vec<Vec<T>> = data.iter().map(|a| vec![a.clone()]).collect();
    for _ in 1..len {
        sets = sets
            .iter()
            .flat_map(|a| {
                data.iter().map(move |b| {
                    let mut n = a.clone();
                    n.push(b.clone());
                    n
                })
            })
            .collect();
    }
    sets
}

/// `Combinations(len)`: first element free, the following ones non-decreasing in index (as in C#).
pub fn combinations<T: Clone>(data: &[T], len: usize) -> Vec<Vec<T>> {
    fn recurse<T: Clone>(set: Vec<T>, data: &[T], len: usize, out: &mut Vec<Vec<T>>) {
        for (index, item) in data.iter().enumerate() {
            let mut next = set.clone();
            next.push(item.clone());
            if len == 1 {
                out.push(next);
            } else {
                recurse(next, &data[index..], len - 1, out);
            }
        }
    }
    let mut out = Vec::new();
    for a in data {
        if len == 1 {
            // Recurse(set, data, 0) maps over data with len==0 -> recursion with len -1: never terminates
            // in C#; never used with len 1 (swap uses len >= 2).
            out.push(vec![a.clone()]);
        } else {
            recurse(vec![a.clone()], data, len - 1, &mut out);
        }
    }
    out
}

/// `Permutations()`: index based, duplicates kept.
pub fn permutations<T: Clone>(data: &[T]) -> Vec<Vec<T>> {
    fn recurse<T: Clone>(
        data: &[T],
        chosen: &mut Vec<bool>,
        result: &mut Vec<T>,
        out: &mut Vec<Vec<T>>,
    ) {
        if chosen.iter().all(|c| *c) {
            out.push(result.clone());
            return;
        }
        for i in 0..data.len() {
            if !chosen[i] {
                chosen[i] = true;
                result.push(data[i].clone());
                recurse(data, chosen, result, out);
                result.pop();
                chosen[i] = false;
            }
        }
    }
    let mut out = Vec::new();
    recurse(
        data,
        &mut vec![false; data.len()],
        &mut Vec::new(),
        &mut out,
    );
    out
}

/// `IntPow`
pub fn int_pow(mut x: i32, mut pow: u32) -> i32 {
    let mut ret: i32 = 1;
    while pow != 0 {
        if pow & 1 == 1 {
            ret = ret.wrapping_mul(x);
        }
        x = x.wrapping_mul(x);
        pow >>= 1;
    }
    ret
}

// ---------------------------------------------------------------------------------------------
// Annotations
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Annotation {
    None,
    Cdr,
    Cdr1,
    Cdr2,
    Cdr3,
    Conserved,
    PossibleGlycan,
    Other,
}

impl Annotation {
    pub fn is_any_cdr(self) -> bool {
        matches!(
            self,
            Annotation::Cdr | Annotation::Cdr1 | Annotation::Cdr2 | Annotation::Cdr3
        )
    }

    pub fn parse(t: &str) -> Annotation {
        match t.to_lowercase().trim() {
            "" => Annotation::None,
            "cdr" => Annotation::Cdr,
            "cdr1" => Annotation::Cdr1,
            "cdr2" => Annotation::Cdr2,
            "cdr3" => Annotation::Cdr3,
            "conserved" => Annotation::Conserved,
            "glycosylationsite" => Annotation::PossibleGlycan,
            _ => Annotation::Other,
        }
    }
}

// ---------------------------------------------------------------------------------------------
// FromSloppyProForma
// ---------------------------------------------------------------------------------------------

/// Returns `(Modified, Bare)` or None for an invalid sequence. Works on UTF-16 like C#; inputs are ASCII.
pub fn from_sloppy_pro_forma(sequence: &str) -> Option<(String, String)> {
    let s: Vec<char> = sequence.chars().collect();
    let sub = |start: usize, len: usize| -> String { s[start..start + len].iter().collect() };
    let mut chunks: Vec<String> = Vec::new();
    let mut depth: i32 = 0;
    let mut last_index: usize = 0;
    let mut in_modification = false;
    for index in 0..s.len() {
        match s[index] {
            '_' => {
                if depth == 0 {
                    if index > last_index {
                        chunks.push(sub(last_index, index - last_index));
                    }
                    last_index = index + 1;
                }
            }
            '+' | '-' => {
                if depth == 0 {
                    if index > last_index {
                        if in_modification {
                            return None;
                        } else {
                            chunks.push(sub(last_index, index - last_index));
                        }
                    }
                    last_index = index;
                    in_modification = true;
                }
            }
            '(' | '[' => {
                if depth == 0 {
                    if index > last_index {
                        chunks.push(sub(last_index, index - last_index));
                    }
                    last_index = index;
                }
                depth += 1;
            }
            ')' | ']' => {
                depth -= 1;
                if depth == 0 {
                    if index as isize - last_index as isize > 0 {
                        chunks.push(sub(last_index, index - last_index + 1));
                    }
                    last_index = index + 1;
                }
            }
            c => {
                if depth == 0 {
                    if c.is_ascii_digit() && !in_modification {
                        if index > last_index {
                            chunks.push(sub(last_index, index - last_index));
                        }
                        last_index = index;
                        in_modification = true;
                    } else if !c.is_ascii_digit() && c != '.' && in_modification {
                        if index > last_index {
                            chunks.push(format!("[{}]", sub(last_index, index - last_index)));
                        }
                        last_index = index;
                        in_modification = false;
                    }
                }
            }
        }
    }
    if s.len() > last_index {
        if in_modification {
            chunks.push(format!("[{}]", sub(last_index, s.len() - last_index)));
        } else {
            chunks.push(sub(last_index, s.len() - last_index));
        }
    }

    let mut aa = String::new();
    let mut final_sequence = String::new();
    for (index, chunk) in chunks.iter().enumerate() {
        let c: Vec<char> = chunk.chars().collect();
        if c[0] == '(' {
            final_sequence.push('[');
            final_sequence.extend(&c[1..c.len() - 1]);
            final_sequence.push(']');
        } else {
            final_sequence.push_str(chunk);
            aa.push_str(chunk);
        }
        if index == 0 && "([-+0123456789".contains(c[0]) {
            final_sequence.push('-');
        }
    }
    Some((final_sequence, aa))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formatting() {
        assert_eq!(fmt_f64(904.9973), "904.9973");
        assert_eq!(fmt_f64(1e15), "1000000000000000");
        assert_eq!(fmt_f64(1e17), "1E+17");
        assert_eq!(fmt_f64(1.2345678901234568e17), "1.2345678901234568E+17");
        assert_eq!(fmt_f64(5e-324), "5E-324");
        assert_eq!(fmt_f64(1_974.609_436_035_156_3), "1974.6094360351562");
        assert_eq!(fmt_f64(1e14), "100000000000000");
        assert_eq!(fmt_f64(0.0001), "0.0001");
        assert_eq!(fmt_f64(0.00001), "1E-05");
        assert_eq!(fmt_f64(-1.7), "-1.7");
        assert_eq!(fmt_f64(1.0), "1");
        assert_eq!(fmt_f64(0.99), "0.99");
        assert_eq!(fmt_fixed(1.0, 2), "1.00");
        assert_eq!(fmt_fixed(0.125, 2), "0.12");
        assert_eq!(fmt_fixed(16.125, 2), "16.12");
        assert_eq!(fmt_fixed(0.375, 2), "0.38");
        assert_eq!(fmt_fixed(1.005, 2), "1.00");
        assert_eq!(fmt_fixed(9.999, 2), "10.00");
    }

    #[test]
    fn sort_matches_reference_small() {
        let mut v = vec![3, 1, 2];
        dotnet_sort(&mut v, |a, b| a.cmp(b));
        assert_eq!(v, vec![1, 2, 3]);
    }

    #[test]
    fn proforma() {
        assert_eq!(
            from_sloppy_pro_forma("VVSVLTVLHQDWLDK(+57.02)").unwrap().0,
            "VVSVLTVLHQDWLDK[+57.02]"
        );
        assert_eq!(
            from_sloppy_pro_forma("LSKADYEKHKVY").unwrap().0,
            "LSKADYEKHKVY"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// More .NET formats (checked against .NET 8, en-GB): G<n>, P<n>, HttpUtility.HtmlEncode
// ---------------------------------------------------------------------------------------------

/// Exact decimal digits of |x| rounded to `sig` significant digits (exact midpoints to even).
/// Returns (digits without leading zeros, decimal exponent of the first digit). x must be finite, != 0.
fn round_significant(x: f64, sig: usize) -> (Vec<u8>, i32) {
    // Rust prints the exact binary value for large precisions; 1100 digits cover every f64.
    let s = format!("{:.1100e}", x.abs());
    let (mant, exp) = s.split_once('e').unwrap();
    let mut exp: i32 = exp.parse().unwrap();
    let all: Vec<u8> = mant
        .bytes()
        .filter(|b| b.is_ascii_digit())
        .map(|b| b - b'0')
        .collect();
    let mut digits: Vec<u8> = all[..sig].to_vec();
    let rest = &all[sig..];
    let first = rest.first().copied().unwrap_or(0);
    let beyond_zero = rest.iter().skip(1).all(|d| *d == 0);
    let round_up =
        first > 5 || (first == 5 && (!beyond_zero || digits.last().is_some_and(|d| d % 2 == 1)));
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, 1);
                digits.pop();
                exp += 1;
                break;
            }
            i -= 1;
            if digits[i] == 9 {
                digits[i] = 0;
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    (digits, exp)
}

/// Common rendering of the "G" format from rounded digits.
fn render_general(negative: bool, digits: &[u8], exp: i32, precision: i32) -> String {
    let mut d: Vec<u8> = digits.to_vec();
    while d.len() > 1 && *d.last().unwrap() == 0 {
        d.pop();
    }
    let s: String = d.iter().map(|x| (b'0' + x) as char).collect();
    let sign = if negative { "-" } else { "" };
    if exp >= precision || exp < -4 {
        let mut out = format!("{}{}", sign, &s[..1]);
        if s.len() > 1 {
            out.push('.');
            out.push_str(&s[1..]);
        }
        out.push_str(&format!(
            "E{}{:02}",
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        ));
        out
    } else if exp < 0 {
        format!("{}0.{}{}", sign, "0".repeat((-exp - 1) as usize), s)
    } else {
        let e = exp as usize;
        if s.len() > e + 1 {
            format!("{}{}.{}", sign, &s[..e + 1], &s[e + 1..])
        } else {
            format!("{}{}{}", sign, s, "0".repeat(e + 1 - s.len()))
        }
    }
}

/// `double.ToString("G<precision>")`
pub fn fmt_g(x: f64, precision: usize) -> String {
    if !x.is_finite() {
        return fmt_f64(x);
    }
    if x == 0.0 {
        return if x.is_sign_negative() {
            "-0".to_string()
        } else {
            "0".to_string()
        };
    }
    let (digits, exp) = round_significant(x, precision);
    render_general(x < 0.0, &digits, exp, precision as i32)
}

/// `int.ToString("G<precision>")`: integer rounding is half away from zero.
pub fn fmt_g_int(v: i64, precision: usize) -> String {
    if v == 0 {
        return "0".to_string();
    }
    let s = v.unsigned_abs().to_string();
    let mut digits: Vec<u8> = s.bytes().map(|b| b - b'0').collect();
    let mut exp = digits.len() as i32 - 1;
    if digits.len() > precision {
        let round_up = digits[precision] >= 5;
        digits.truncate(precision);
        if round_up {
            let mut i = digits.len();
            loop {
                if i == 0 {
                    digits.insert(0, 1);
                    digits.pop();
                    exp += 1;
                    break;
                }
                i -= 1;
                if digits[i] == 9 {
                    digits[i] = 0;
                } else {
                    digits[i] += 1;
                    break;
                }
            }
        }
    }
    render_general(v < 0, &digits, exp, precision as i32)
}

/// `double.ToString("P<decimals>")` (en-GB: `n%`, group separator ',').
pub fn fmt_p(x: f64, decimals: usize) -> String {
    if x.is_nan() {
        return "NaN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 {
            "∞%".to_string()
        } else {
            "-∞%".to_string()
        };
    }
    // Exact decimal shift by 2 then fixed formatting with exact midpoints to even.
    let exact = format!("{:.1100}", x.abs());
    let (ip, fp) = exact.split_once('.').unwrap();
    let mut fp = fp.to_string();
    let shifted_int = format!("{}{}", ip, &fp[..2]);
    fp = fp[2..].to_string();
    let value_str = format!("{}.{}", shifted_int.trim_start_matches('0'), fp);
    let value_str = if value_str.starts_with('.') {
        format!("0{}", value_str)
    } else {
        value_str
    };
    // Reuse the fixed formatter on the decimal string
    let fixed = fixed_from_decimal_string(&value_str, decimals);
    let (int_part, frac) = match fixed.split_once('.') {
        Some((a, b)) => (a.to_string(), Some(b.to_string())),
        None => (fixed.clone(), None),
    };
    let mut grouped = String::new();
    for (i, c) in int_part.chars().enumerate() {
        if i > 0 && (int_part.len() - i) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(c);
    }
    let is_zero = fixed.chars().all(|c| c == '0' || c == '.');
    let sign = if x < 0.0 && !is_zero { "-" } else { "" };
    match frac {
        Some(f) => format!("{}{}.{}%", sign, grouped, f),
        None => format!("{}{}%", sign, grouped),
    }
}

/// Fixed point rounding of an exact non negative decimal string ("123.456…"), midpoints to even.
fn fixed_from_decimal_string(s: &str, decimals: usize) -> String {
    let (int_part, frac) = s.split_once('.').unwrap_or((s, ""));
    let frac = frac.trim_end_matches('0');
    let mut digits: Vec<u8> = int_part.bytes().map(|b| b - b'0').collect();
    if digits.is_empty() {
        digits.push(0);
    }
    let mut kept: Vec<u8> = frac.bytes().take(decimals).map(|b| b - b'0').collect();
    kept.resize(decimals, 0);
    let rest = if frac.len() > decimals {
        &frac[decimals..]
    } else {
        ""
    };
    let last_even = kept
        .last()
        .map_or(digits.last().is_none_or(|d| d % 2 == 0), |d| d % 2 == 0);
    let round_up = !rest.is_empty()
        && (rest.as_bytes()[0] > b'5'
            || (rest.as_bytes()[0] == b'5' && (rest.len() > 1 || !last_even)));
    digits.extend_from_slice(&kept);
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, 1);
                break;
            }
            i -= 1;
            if digits[i] == 9 {
                digits[i] = 0;
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let split = digits.len() - decimals;
    let mut out: String = digits[..split].iter().map(|d| (b'0' + d) as char).collect();
    if decimals > 0 {
        out.push('.');
        out.extend(digits[split..].iter().map(|d| (b'0' + d) as char));
    }
    out
}

/// `System.Web.HttpUtility.HtmlEncode`
pub fn html_encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '&' => out.push_str("&amp;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            c if ('\u{a0}'..='\u{ff}').contains(&c) || (c as u32) > 0xFFFF => {
                out.push_str(&format!("&#{};", c as u32))
            }
            c => out.push(c),
        }
    }
    out
}

#[cfg(test)]
mod format_tests {
    use super::*;

    /// Expected values printed by .NET 8 (en-GB), see HTML_PORT_NOTES.md
    #[test]
    fn dotnet_general_and_percent() {
        let cases: [(f64, &str, &str, &str); 14] = [
            (1234.0, "1.23E+03", "1234", "123,400.00%"),
            (12345.0, "1.23E+04", "1.234E+04", "1,234,500.00%"),
            (123456.0, "1.23E+05", "1.235E+05", "12,345,600.00%"),
            (0.125, "0.125", "0.125", "12.50%"),
            (1.0 / 3.0, "0.333", "0.3333", "33.33%"),
            (99.95, "100", "99.95", "9,995.00%"),
            (999.5, "1E+03", "999.5", "99,950.00%"),
            (0.00012345, "0.000123", "0.0001234", "0.01%"),
            (1e-5, "1E-05", "1E-05", "0.00%"),
            (0.08455, "0.0846", "0.08455", "8.46%"),
            (-1234.5, "-1.23E+03", "-1234", "-123,450.00%"),
            (
                1.5e20,
                "1.5E+20",
                "1.5E+20",
                "15,000,000,000,000,000,000,000.00%",
            ),
            (2.675, "2.67", "2.675", "267.50%"),
            (0.0, "0", "0", "0.00%"),
        ];
        for (x, g3, g4, p2) in cases {
            assert_eq!(fmt_g(x, 3), g3, "G3 {}", x);
            assert_eq!(fmt_g(x, 4), g4, "G4 {}", x);
            assert_eq!(fmt_p(x, 2), p2, "P2 {}", x);
        }
        assert_eq!(fmt_g_int(1000, 3), "1E+03");
        assert_eq!(fmt_g_int(12345, 4), "1.235E+04");
        assert_eq!(fmt_g_int(100, 3), "100");
        assert_eq!(
            html_encode("a<b>&\"' é → \u{a0} 😀"),
            "a&lt;b&gt;&amp;&quot;&#39; &#233; → &#160; &#128512;"
        );
    }
}

/// `new System.Random(seed)` (.NET seeded, "Net5CompatSeedImpl": Knuth subtractive generator).
pub struct DotnetRandom {
    seed_array: [i32; 56],
    inext: usize,
    inextp: usize,
}

impl DotnetRandom {
    pub fn new(seed: i32) -> DotnetRandom {
        const MBIG: i32 = i32::MAX;
        const MSEED: i32 = 161803398;
        let mut sa = [0i32; 56];
        let subtraction = if seed == i32::MIN {
            i32::MAX
        } else {
            seed.abs()
        };
        let mut mj = MSEED - subtraction;
        sa[55] = mj;
        let mut mk = 1i32;
        let mut ii = 0usize;
        for _ in 1..55 {
            ii += 21;
            if ii >= 55 {
                ii -= 55;
            }
            sa[ii] = mk;
            mk = mj.wrapping_sub(mk);
            if mk < 0 {
                mk = mk.wrapping_add(MBIG);
            }
            mj = sa[ii];
        }
        for _ in 1..5 {
            for i in 1..56 {
                let mut n = i + 30;
                if n >= 55 {
                    n -= 55;
                }
                sa[i] = sa[i].wrapping_sub(sa[1 + n]);
                if sa[i] < 0 {
                    sa[i] = sa[i].wrapping_add(MBIG);
                }
            }
        }
        DotnetRandom {
            seed_array: sa,
            inext: 0,
            inextp: 21,
        }
    }

    fn internal_sample(&mut self) -> i32 {
        let mut a = self.inext + 1;
        if a >= 56 {
            a = 1;
        }
        let mut b = self.inextp + 1;
        if b >= 56 {
            b = 1;
        }
        let mut ret = self.seed_array[a].wrapping_sub(self.seed_array[b]);
        if ret == i32::MAX {
            ret -= 1;
        }
        if ret < 0 {
            ret = ret.wrapping_add(i32::MAX);
        }
        self.seed_array[a] = ret;
        self.inext = a;
        self.inextp = b;
        ret
    }

    /// `Next(maxValue)`
    pub fn next(&mut self, max_value: i32) -> i32 {
        let sample = self.internal_sample() as f64 * (1.0 / i32::MAX as f64);
        (sample * max_value as f64) as i32
    }
}
