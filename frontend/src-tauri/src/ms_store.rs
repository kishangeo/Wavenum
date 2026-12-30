//! Updates of the copy from the Microsoft Store, inside the app: the Store is asked whether a newer package is
//! ready, then downloads and installs it without its own window opening. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
use windows::core::{AgileReference, Interface, Result, PCWSTR};
use windows::ApplicationModel::{Package, PackageSignatureKind};
use windows::Services::Store::{StoreContext, StorePackageUpdateState};
use windows::Win32::Foundation::HWND;
use windows::Win32::System::Recovery::{RegisterApplicationRestart, REGISTER_APPLICATION_RESTART_FLAGS};
use windows::Win32::UI::Shell::IInitializeWithWindow;

/// Whether this program was installed by the Store (which signs its packages).
pub fn copy() -> bool {
    Package::Current().and_then(|p| p.SignatureKind()).is_ok_and(|k| k == PackageSignatureKind::Store)
}

/// Whether the Store has a newer version for this computer.
pub fn available() -> Result<bool> {
    Ok(StoreContext::GetDefault()?.GetAppAndOptionalStorePackageUpdatesAsync()?.join()?.Size()? > 0)
}

/// Starts the update; `on_main` runs its argument on the window's thread, where the Store may ask for consent.
/// Windows closes the app to replace it and opens it again, so this returns only when nothing was installed.
pub fn install(hwnd: isize, on_main: impl FnOnce(Box<dyn FnOnce() + Send>)) -> std::result::Result<(), String> {
    let store = |e: windows::core::Error| format!("The Microsoft Store could not update Wavenum: {} ({:#010x})", e.message(), e.code().0);
    let updates = StoreContext::GetDefault().and_then(|c| c.GetAppAndOptionalStorePackageUpdatesAsync()?.join()).map_err(store)?;
    if updates.Size().map_err(store)? == 0 {
        return Err("The Microsoft Store has no newer version for this computer yet.".into());
    }
    let updates = AgileReference::new(&updates).map_err(store)?;
    let (tx, rx) = std::sync::mpsc::channel();
    on_main(Box::new(move || {
        let start = || {
            let (c, updates) = (StoreContext::GetDefault()?, updates.resolve()?);
            unsafe {
                c.cast::<IInitializeWithWindow>()?.Initialize(HWND(hwnd as _))?;
                let _ = RegisterApplicationRestart(PCWSTR::null(), REGISTER_APPLICATION_RESTART_FLAGS(0));
            }
            if c.CanSilentlyDownloadStorePackageUpdates()? {
                c.TrySilentDownloadAndInstallStorePackageUpdatesAsync(&updates)
            } else {
                c.RequestDownloadAndInstallStorePackageUpdatesAsync(&updates)
            }
        };
        let _ = tx.send(start());
    }));
    let state = rx.recv().map_err(|e| e.to_string())?.and_then(|op| op.join()?.OverallState()).map_err(store)?;
    match state {
        StorePackageUpdateState::Completed => Ok(()),
        StorePackageUpdateState::Canceled => Err("The update was cancelled.".into()),
        StorePackageUpdateState::ErrorLowBattery => Err("The battery is too low to install the update: connect the charger and try again.".into()),
        StorePackageUpdateState::ErrorWiFiRecommended | StorePackageUpdateState::ErrorWiFiRequired => Err("The Microsoft Store waits for Wi-Fi to download the update.".into()),
        s => Err(format!("The Microsoft Store could not install the update (state {}). Try again later.", s.0)),
    }
}
