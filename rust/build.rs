fn main() {
    if cfg!(feature = "extension") && std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos")
    {
        // Resolve CPython symbols from the importing interpreter.
        println!("cargo:rustc-cdylib-link-arg=-Wl,-undefined,dynamic_lookup");
    }
}
