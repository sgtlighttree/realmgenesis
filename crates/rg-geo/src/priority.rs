//! Work in the background must not hold up what the user sees. macOS gives each thread a class
//! ("quality of service") that says who goes first, and a new thread doesn't take it over from the
//! one that starts it: it gets the normal one. So helper threads have to be told.

use std::cell::Cell;

thread_local! {
    static LOW: Cell<bool> = const { Cell::new(false) };
}

/// From now on this thread works in the background ("utility"). Only macOS needs it.
pub fn lower_priority() {
    LOW.set(true);
    #[cfg(target_os = "macos")]
    // SAFETY: only changes the calling thread's scheduling class; plain-value arguments.
    // A failure just leaves the default class, so the result is ignored.
    unsafe {
        libc::pthread_set_qos_class_self_np(libc::qos_class_t::QOS_CLASS_UTILITY, 0);
    }
}

/// For the threads that this one starts: `let priority = Priority::here();` before, and
/// `priority.take_on();` first thing in each.
#[derive(Clone, Copy)]
pub struct Priority {
    low: bool,
}

impl Priority {
    pub fn here() -> Self {
        Self { low: LOW.get() }
    }

    pub fn take_on(self) {
        if self.low {
            lower_priority();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn helpers_take_it_on() {
        std::thread::spawn(|| {
            let from_one = |p: Priority| std::thread::spawn(move || (p.take_on(), LOW.get()).1).join().unwrap();
            assert!(!from_one(Priority::here()));
            lower_priority();
            assert!(from_one(Priority::here()));
        })
        .join()
        .unwrap();
    }
}
