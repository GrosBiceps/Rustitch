//! `dotnet_sort` must reproduce .NET `List<T>.Sort` exactly, including the order of ties.
//! Cases generated with .NET 8 (`(score, index)` sorted with `b.score.CompareTo(a.score)`).

#[test]
fn matches_dotnet_list_sort() {
    let cases = include_str!("dotnet_sort_cases.txt");
    for (n, line) in cases.lines().enumerate() {
        let (input, expected) = line.split_once('|').unwrap();
        let values: Vec<i32> = input.split(' ').map(|v| v.parse().unwrap()).collect();
        let expected: Vec<usize> = expected.split(' ').map(|v| v.parse().unwrap()).collect();
        let mut items: Vec<(i32, usize)> = values.iter().cloned().zip(0..).collect();
        stitch::helper::dotnet_sort(&mut items, |a, b| b.0.cmp(&a.0));
        let got: Vec<usize> = items.iter().map(|x| x.1).collect();
        assert_eq!(got, expected, "case {} (n = {})", n, values.len());
    }
}
