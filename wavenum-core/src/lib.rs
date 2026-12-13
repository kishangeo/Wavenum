//! Wavenum core: spectral file parsing, preprocessing, peak fitting, library matching and PCA.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

pub mod analysis;
pub mod builder;
pub mod crystal;
pub mod formats;
pub mod library;
pub mod linalg;
pub mod maps;
pub mod matching;
pub mod peaks;
pub mod processing;
pub mod sgd;
mod starter_data;
pub mod util;
