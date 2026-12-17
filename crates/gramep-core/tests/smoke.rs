#[test]
fn workspace_builds() {
    assert_eq!(gramep_core::VERSION, env!("CARGO_PKG_VERSION"));
}
