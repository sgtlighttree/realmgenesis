//! What the Mac does its own way.

use objc2::ffi::class_addMethod;
use objc2::runtime::{AnyObject, Imp, Sel};
use objc2::{msg_send, sel, MainThreadMarker};
use objc2_app_kit::{NSApplication, NSApplicationTerminateReply};
use std::sync::atomic::{AtomicBool, Ordering};

/// Would quitting now lose work? `documents::ask` keeps it up to date.
pub static WORK_AT_RISK: AtomicBool = AtomicBool::new(false);

/// ⌘Q, "Quit" in the menu and in the Dock, and logging out all end an app at once, unless its
/// delegate says no. winit's delegate has no say in it, so give it one: with unsaved work it closes
/// the window instead, which asks (`documents::ask`) and then ends the app too.
pub fn ask_before_quitting() {
    let Some(main) = MainThreadMarker::new() else { return };
    let app = NSApplication::sharedApplication(main);
    let Some(delegate) = app.delegate() else { return };
    let class = AsRef::<AnyObject>::as_ref(&*delegate).class();
    let answer: extern "C-unwind" fn(&AnyObject, Sel, &NSApplication) -> NSApplicationTerminateReply = should_terminate;
    // SAFETY: the function has the arguments and the result of `applicationShouldTerminate:`, which
    // is what the type string says too (an unsigned long; the object, the selector, an object).
    // If winit has the method some day, this changes nothing and its own is used.
    unsafe {
        let answer: Imp = std::mem::transmute(answer);
        class_addMethod((&raw const *class).cast_mut(), sel!(applicationShouldTerminate:), answer, c"Q@:@".as_ptr());
    }
    // An application looks up what its delegate can do when it gets it.
    app.setDelegate(None);
    app.setDelegate(Some(&delegate));
}

extern "C-unwind" fn should_terminate(_: &AnyObject, _: Sel, app: &NSApplication) -> NSApplicationTerminateReply {
    if !WORK_AT_RISK.load(Ordering::Relaxed) {
        return NSApplicationTerminateReply::TerminateNow;
    }
    for window in app.windows() {
        window.makeKeyAndOrderFront(None); // it may be in the Dock
        window.performClose(None);
    }
    NSApplicationTerminateReply::TerminateCancel
}

/// What the Dock and ⌘Q do, right after this frame: the system doesn't do it in the middle of one,
/// and winit couldn't take it there.
pub fn quit() {
    let Some(main) = MainThreadMarker::new() else { return };
    let app = NSApplication::sharedApplication(main);
    // SAFETY: every object has this method, and `terminate:` takes one object, which may be nil.
    let _: () = unsafe { msg_send![&app, performSelector: sel!(terminate:), withObject: None::<&AnyObject>, afterDelay: 0.0f64] };
}
