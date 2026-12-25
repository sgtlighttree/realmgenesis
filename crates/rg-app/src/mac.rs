//! What the Mac does its own way.

/// ⌘Q and "Quit" in the menu end an app at once, and nobody could ask about unsaved work. Here they
/// close the window instead, which asks (`documents::ask`) and then ends the app too. "Quit" in the
/// Dock still ends it at once.
pub fn quit_closes_the_window() {
    use objc2::{sel, MainThreadMarker};
    let Some(main) = MainThreadMarker::new() else { return };
    let Some(menu) = objc2_app_kit::NSApplication::sharedApplication(main).mainMenu() else { return };
    for sub in (0..menu.numberOfItems()).filter_map(|i| menu.itemAtIndex(i)?.submenu()) {
        for item in (0..sub.numberOfItems()).filter_map(|i| sub.itemAtIndex(i)) {
            if item.action() == Some(sel!(terminate:)) {
                // SAFETY: windows have `performClose:`; without a target it goes to the front one.
                unsafe { item.setAction(Some(sel!(performClose:))) };
            }
        }
    }
}
