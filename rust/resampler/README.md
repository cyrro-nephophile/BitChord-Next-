# Native Rust resampler

BitChord's analysis resampler is implemented in Rust and linked into the
Android native analyzer as a static library. The existing C++ vector interface
and JNI entry point remain unchanged.

## Local prerequisites

1. Install the stable Rust toolchain with rustup.
2. Add the Android targets used by this app:

   rustup target add aarch64-linux-android armv7-linux-androideabi x86_64-linux-android

3. Install the pinned Android Cargo bridge:

   cargo install cargo-ndk --version 4.1.2 --locked

4. Install the Android SDK and NDK through Android Studio. cargo-ndk detects
   the normal SDK location; for a custom NDK location, set ANDROID_NDK_HOME.

Then build the Android app normally with Gradle, for example:

   ./gradlew assembleDevDebug

CMake invokes cargo-ndk for the ABI Gradle is currently building. The Rust
archive is generated inside the CMake build directory and is not committed.

## Tests

Run the platform-independent Rust tests on the host:

   cargo test --locked --manifest-path rust/resampler/Cargo.toml

The tests cover identity conversion, invalid inputs, output length, DC gain,
passband preservation, anti-alias rejection, the non-integer-rate fallback,
and the C ABI buffer contract.

## Scope

Only the analysis resampler is Rust in this first migration. Kotlin still owns
Android lifecycle and playback orchestration, and the other C/C++ native
components are unchanged.
