//! RealmGenesis desktop + web entry points. All app logic lives in `app.rs`.

// What is worked out here is only shown, never stored in a world, so it needn't be the same on
// every computer (rg-geo/src/det.rs).
#![allow(clippy::disallowed_methods)]

mod app;
#[cfg(not(target_arch = "wasm32"))]
mod autosave;
mod before;
mod climate_job;
mod close_ups;
mod clouds;
mod typhoons;
mod detail;
mod commands;
mod console;
#[cfg(not(target_arch = "wasm32"))]
mod documents;
mod exporting;
mod files;
mod finished_maps;
mod drawn_view;
mod my_fonts;
mod my_looks;
mod my_maps;
mod scenery;
mod sharpness;
mod shown;
mod history;
mod land_shape;
#[cfg(target_os = "macos")]
mod mac;
mod measure_drawing;
mod normals;
mod worldgen;
mod people_edits;
mod tiles;
mod ui;

#[cfg(not(target_arch = "wasm32"))]
fn main() -> eframe::Result {
    // `realmgenesis mcp <world file>`: no window, an agent asks (docs/design/agent-api.md).
    // `realmgenesis <world file>` opens it (app.rs).
    let mut words = std::env::args_os().skip(1);
    if words.next().is_some_and(|w| w == "mcp") {
        let done = match words.next() {
            Some(file) => rg_mcp::serve(std::path::Path::new(&file)),
            None => Err("which world? realmgenesis mcp <world file>".into()),
        };
        if let Err(why) = done {
            eprintln!("{why}");
            std::process::exit(1);
        }
        return Ok(());
    }
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("warn")).init();
    let mut graphics = egui_wgpu::WgpuConfiguration::default();
    if let egui_wgpu::WgpuSetup::CreateNew(setup) = &mut graphics.wgpu_setup {
        // The card's own clock, where it has one, for the window Performance.
        let usual = setup.device_descriptor.clone();
        setup.device_descriptor = std::sync::Arc::new(move |adapter| {
            let mut d = usual(adapter);
            d.required_features |= adapter.features() & rg_render::timer::FEATURE;
            d
        });
    }
    let options = eframe::NativeOptions {
        wgpu_options: graphics,
        viewport: egui::ViewportBuilder::default()
            .with_title("RealmGenesis")
            .with_inner_size([1440.0, 900.0])
            .with_min_inner_size([800.0, 500.0]),
        renderer: eframe::Renderer::Wgpu,
        ..Default::default()
    };
    eframe::run_native("RealmGenesis", options, Box::new(|cc| {
        #[cfg(target_os = "macos")]
        mac::ask_before_quitting();
        Ok(Box::new(app::RealmApp::new(cc)))
    }))
}

#[cfg(target_arch = "wasm32")]
fn main() {
    use wasm_bindgen::JsCast as _;
    eframe::WebLogger::init(log::LevelFilter::Warn).ok();
    wasm_bindgen_futures::spawn_local(async {
        let document = web_sys::window().expect("no window").document().expect("no document");
        let canvas = document
            .get_element_by_id("realmgenesis")
            .expect("missing #realmgenesis canvas")
            .dyn_into::<web_sys::HtmlCanvasElement>()
            .expect("#realmgenesis is not a canvas");
        let result = eframe::WebRunner::new()
            .start(canvas, eframe::WebOptions::default(), Box::new(|cc| Ok(Box::new(app::RealmApp::new(cc)))))
            .await;
        if let Some(el) = document.get_element_by_id("loading") {
            match result {
                Ok(()) => el.remove(),
                Err(e) => el.set_inner_html(&format!("<p>RealmGenesis couldn't start: {e:?}</p><p>It needs a browser with WebGPU.</p>")),
            }
        }
    });
}
