# mountains

Landscape evolution: uplift, river incision by the stream-power law and hillslope creep, written from the published equations.

This is the engine behind [mountains](https://modlit.io/mountains/), which runs in the browser as WebAssembly, with nothing to install. The write-up is at [modlit.io/projects/mountains](https://modlit.io/projects/mountains/): *How rivers limit the height of mountains*.

Inspired by [fastscapelib](https://github.com/fastscape-lem/fastscapelib).

## How it's checked

About 260 lines of Rust, checked against the steady-state slope–area law to within 2%.

## Build

You need Rust (via [rustup](https://rustup.rs)) and the WebAssembly target:

```
rustup target add wasm32-unknown-unknown
cargo test --release
cargo build --release --target wasm32-unknown-unknown
```

The engine is then `target/wasm32-unknown-unknown/release/mountains.wasm`, the file the page loads.

## Licence

MIT, see [LICENSE](LICENSE).
