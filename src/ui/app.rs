use eframe::egui;
use std::path::PathBuf;

use crate::home::{self, HomeAction};
use crate::model::{SeqKind, Sequence};
use crate::seqview::{self, Document};

use crate::{export, formats, newseq, tabs, titlebar};

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Document),
}

enum Choice {
    Save,
    Discard,
    Cancel,
}

impl Tab {
    pub fn title(&self) -> String {
        match self {
            Tab::Home => "Home".to_owned(),
            Tab::NewSequence => "New Sequence".to_owned(),
            Tab::Sequence(d) => {
                if d.history.is_dirty() {
                    format!("{} •", d.seq.name)
                } else {
                    d.seq.name.clone()
                }
            }        }
    }
}

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub tabs: Vec<Tab>,
    pub active: usize,
    pub error: Option<String>,
    pub pending_close: Option<usize>,
    pub quit_pending: bool,
    pub allow_close: bool,
}

impl Default for GeneRs {
    fn default() -> Self {
        Self {
            project_folder: None,
            recent_files: load_list("recent_files.txt"),
            recent_projects: load_list("recent_projects.txt"),
            tabs: vec![Tab::Home],
            active: 0,
            error: None,
            pending_close: None,
            quit_pending: false,
            allow_close: false,
        }
    }
}

impl GeneRs {
    pub fn open_sequence(&mut self, path: PathBuf) {
        match formats::read_path(&path) {
            Ok(seqs) => {
                self.error = None;
                self.recent_files.retain(|p| p != &path);
                self.recent_files.insert(0, path.clone());
                self.recent_files.truncate(10);
                save_list("recent_files.txt", &self.recent_files);

                for s in seqs {
                    let mut doc = Document::new(s);
                    doc.source = Some(path.clone());
                    self.tabs.push(Tab::Sequence(doc));
                }
                self.active = self.tabs.len() - 1;
                self.active = self.tabs.len() - 1;
            }
            Err(e) => {
                self.error = Some(format!("{}: {e}", home::file_name(&path)));
            }
        }
    }

        fn request_close(&mut self, i: usize) {
        let dirty = matches!(self.tabs.get(i), Some(Tab::Sequence(d)) if d.history.is_dirty());
        if dirty {
            self.pending_close = Some(i);
        } else {
            self.close_tab(i);
        }
    }

    fn unsaved_dialog(&mut self, ctx: &egui::Context) {
        let Some(i) = self.pending_close else {
            return;
        };
        let name = match self.tabs.get(i) {
            Some(Tab::Sequence(d)) => d.seq.name.clone(),
            _ => {
                self.pending_close = None;
                return;
            }
        };

        let mut choice = None;
        let modal = egui::Modal::new(egui::Id::NULL.with("unsaved_modal")).show(ctx, |ui| {
            ui.set_width(320.0);
            ui.heading("Unsaved changes");
            ui.add_space(4.0);
            ui.label(format!("“{name}” has changes that haven't been saved."));
            ui.add_space(10.0);
            ui.horizontal(|ui| {
                if ui.button("Save").clicked() {
                    choice = Some(Choice::Save);
                }
                if ui.button("Don't save").clicked() {
                    choice = Some(Choice::Discard);
                }
                if ui.button("Cancel").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });
        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Save) => {
                self.active = i;
                self.save_active(false);
                // Si se canceló el diálogo de guardado, la pestaña sigue con cambios y no se cierra.
                let still_dirty =
                    matches!(self.tabs.get(i), Some(Tab::Sequence(d)) if d.history.is_dirty());
                if !still_dirty {
                    self.close_tab(i);
                }
                self.pending_close = None;
            }
            Some(Choice::Discard) => {
                self.close_tab(i);
                self.pending_close = None;
            }
            Some(Choice::Cancel) => self.pending_close = None,
            None => {}
        }
    }

    fn menu_state(&self) -> titlebar::MenuState {
        let doc = match self.tabs.get(self.active) {
            Some(Tab::Sequence(d)) => Some(d),
            _ => None,
        };
        titlebar::MenuState {
            has_doc: doc.is_some(),
            can_undo: doc.map_or(false, |d| d.history.can_undo()),
            can_redo: doc.map_or(false, |d| d.history.can_redo()),
            has_selection: doc.map_or(false, |d| d.view.selection().is_some()),
            tab: doc.map(|d| d.view.tab),
            tabs: self.tabs.iter().map(|t| t.title()).collect(),
            active: self.active,
        }
    }

    pub fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|p| p != &path);
        self.recent_projects.insert(0, path.clone());
        self.recent_projects.truncate(10);
        save_list("recent_projects.txt", &self.recent_projects);
        self.project_folder = Some(path);
    }

    fn open_new_tab(&mut self) {
        if let Some(i) = self.tabs.iter().position(|t| matches!(t, Tab::NewSequence)) {
            self.active = i;
        } else {
            self.tabs.push(Tab::NewSequence);
            self.active = self.tabs.len() - 1;
        }
    }

    fn close_tab(&mut self, i: usize) {
        if i == 0 || i >= self.tabs.len() {
            return;
        }
        self.tabs.remove(i);
        if i < self.active || self.active >= self.tabs.len() {
            self.active = self.active.saturating_sub(1);
        }
    }

    fn create_sequence(&mut self, kind: SeqKind) {
        self.tabs[self.active] = Tab::Sequence(Document::new(Sequence::new_empty(kind)));
    }

        fn save_active(&mut self, save_as: bool) {
        let result: Result<(), String> = {
            let Some(Tab::Sequence(doc)) = self.tabs.get_mut(self.active) else {
                return;
            };
            let target = match (&doc.save_path, save_as) {
                (Some(p), false) => Some(p.clone()),
                _ => {
                    let mut dlg = rfd::FileDialog::new()
                        .set_file_name(format!("{}.gb", doc.seq.name))
                        .add_filter("GenBank", &["gb", "gbk"])
                        .add_filter("FASTA", &["fa", "fasta"]);
                    if let Some(dir) = doc.source.as_ref().and_then(|p| p.parent()) {
                        dlg = dlg.set_directory(dir);
                    }
                    dlg.save_file()
                }
            };
            let Some(mut path) = target else {
                return;
            };
            if path.extension().is_none() {
                path.set_extension("gb");
            }
            match export::write_path(&doc.seq, &path) {
                Ok(()) => {
                    doc.history.mark_saved();
                    doc.save_path = Some(path);
                    Ok(())
                }
                Err(e) => Err(format!("{}: {e}", home::file_name(&path))),
            }
        };
        self.error = result.err();
    }
        fn has_unsaved(&self) -> bool {
        self.tabs
            .iter()
            .any(|t| matches!(t, Tab::Sequence(d) if d.history.is_dirty()))
    }

    fn quit(&mut self, ctx: &egui::Context) {
        self.allow_close = true;
        self.quit_pending = false;
        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
    }

    fn quit_dialog(&mut self, ctx: &egui::Context) {
        if !self.quit_pending {
            return;
        }
        let names: Vec<String> = self
            .tabs
            .iter()
            .filter_map(|t| match t {
                Tab::Sequence(d) if d.history.is_dirty() => Some(d.seq.name.clone()),
                _ => None,
            })
            .collect();
        if names.is_empty() {
            self.quit_pending = false;
            return;
        }

        let mut choice = None;
        let modal = egui::Modal::new(egui::Id::NULL.with("quit_modal")).show(ctx, |ui| {
            ui.set_width(340.0);
            ui.heading("Unsaved changes");
            ui.add_space(4.0);
            ui.label("These sequences have changes that haven't been saved:");
            for n in &names {
                ui.label(format!("• {n}"));
            }
            ui.add_space(10.0);
            ui.horizontal(|ui| {
                if ui.button("Save all").clicked() {
                    choice = Some(Choice::Save);
                }
                if ui.button("Quit without saving").clicked() {
                    choice = Some(Choice::Discard);
                }
                if ui.button("Cancel").clicked() {
                    choice = Some(Choice::Cancel);
                }
            });
        });
        if choice.is_none() && modal.should_close() {
            choice = Some(Choice::Cancel);
        }

        match choice {
            Some(Choice::Save) => {
                for i in 0..self.tabs.len() {
                    if matches!(self.tabs.get(i), Some(Tab::Sequence(d)) if d.history.is_dirty()) {
                        self.active = i;
                        self.save_active(false);
                    }
                }
                // Si se canceló algún guardado, no se cierra.
                if !self.has_unsaved() {
                    self.quit(ctx);
                }
            }
            Some(Choice::Discard) => self.quit(ctx),
            Some(Choice::Cancel) => self.quit_pending = false,
            None => {}
        }
    }
}

impl eframe::App for GeneRs {
    fn clear_color(&self, _visuals: &egui::Visuals) -> [f32; 4] {
        egui::Rgba::TRANSPARENT.to_array()
    }

    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let mut action = HomeAction::None;
        let mut dismiss_error = false;

        // Fondo redondeado de toda la ventana (los paneles de las esquinas son transparentes).
        let maximized = ui.input(|i| {
            i.viewport().maximized.unwrap_or(false) || i.viewport().fullscreen.unwrap_or(false)
        });
        let radius: u8 = if maximized { 0 } else { 10 };
        let window_rect = ui.max_rect();
        ui.painter().rect_filled(
            window_rect,
            egui::CornerRadius::same(radius),
            ui.visuals().panel_fill,
        );

        let st = self.menu_state();
        let close_clicked = titlebar::show(ui, "gene-rs", &st, &mut action);
        let os_close = ui.input(|i| i.viewport().close_requested());
        if (close_clicked || os_close) && !self.allow_close {
            if self.has_unsaved() {
                if os_close {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::CancelClose);
                }
                self.quit_pending = true;
            } else if close_clicked {
                ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
        
        let os_close = ui.input(|i| i.viewport().close_requested());
        if (close_clicked || os_close) && !self.allow_close {
            if self.has_unsaved() {
                if os_close {
                    ui.ctx().send_viewport_cmd(egui::ViewportCommand::CancelClose);
                }
                self.quit_pending = true;
            } else if close_clicked {
                ui.ctx().send_viewport_cmd(egui::ViewportCommand::Close);
            }
        }
        let (save, save_as) = ui.input(|i| {
            let s = i.modifiers.command && i.key_pressed(egui::Key::S);
            (s && !i.modifiers.shift, s && i.modifiers.shift)
        });
        if save {
            self.save_active(false);
        } else if save_as {
            self.save_active(true);
        }

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .frame(egui::Frame::side_top_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| home::project_panel(ui, self, &mut action));

        egui::CentralPanel::default()
            .frame(egui::Frame::central_panel(ui.style()).fill(egui::Color32::TRANSPARENT))
            .show(ui, |ui| {
            tabs::show(ui, self, &mut action);
            home::toolbar(ui, &mut action);

            if let Some(err) = &self.error {
                ui.horizontal(|ui| {
                    ui.colored_label(egui::Color32::LIGHT_RED, err);
                    if ui.small_button("×").clicked() {
                        dismiss_error = true;
                    }
                });
            }

            let idx = self.active;
            if matches!(self.tabs[idx], Tab::Home) {
                home::content(ui, self, &mut action);
            } else if matches!(self.tabs[idx], Tab::NewSequence) {
                newseq::show(ui, &mut action);
            } else if let Tab::Sequence(doc) = &mut self.tabs[idx] {
                seqview::show(ui, doc);
            }
        });

        if dismiss_error {
            self.error = None;
        }

        let ctx = ui.ctx().clone();
        self.unsaved_dialog(&ctx);
        self.quit_dialog(&ctx);

        match action {
            HomeAction::OpenFolder => {
                if let Some(p) = rfd::FileDialog::new().pick_folder() {
                    self.open_project(p);
                }
            }
            HomeAction::OpenFile => {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter(
                        "Secuencias",
                        &["fa", "fasta", "fna", "faa", "fas", "gb", "gbk", "genbank", "gbff"],
                    )
                    .pick_file()
                {
                    self.open_sequence(p);
                }
            }
            HomeAction::OpenRecentFile(p) => self.open_sequence(p),
            HomeAction::OpenRecentProject(p) => self.open_project(p),
            HomeAction::NewSequence => self.open_new_tab(),
            HomeAction::CreateSequence(kind) => self.create_sequence(kind),
            HomeAction::SelectTab(i) => self.active = i,
            HomeAction::CloseTab(i) => self.request_close(i),
            HomeAction::Import => { /* TODO */ }
            HomeAction::None => {}
                        HomeAction::Save => self.save_active(false),
            HomeAction::SaveAs => self.save_active(true),
            HomeAction::Undo => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.undo();
                }
            }
            HomeAction::Redo => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.redo();
                }
            }
            HomeAction::Copy => {
                if let Some(Tab::Sequence(d)) = self.tabs.get(self.active) {
                    d.copy_selection(&ctx);
                }
            }
            HomeAction::SelectAll => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.select_all();
                }
            }
            HomeAction::Find => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.open_search();
                }
            }
            HomeAction::SetDocTab(t) => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.view.tab = t;
                }
            }
            HomeAction::ResetZoom => {
                if let Some(Tab::Sequence(d)) = self.tabs.get_mut(self.active) {
                    d.view.zoom = 1.0;
                }
            }
        }
        if !maximized {
            let color = ui.visuals().widgets.noninteractive.bg_stroke.color;
            ui.ctx()
                .layer_painter(egui::LayerId::new(
                    egui::Order::Foreground,
                    egui::Id::NULL.with("window_border"),
                ))
                .rect_stroke(
                    window_rect,
                    egui::CornerRadius::same(radius),
                    egui::Stroke::new(1.0, color),
                    egui::StrokeKind::Inside,
                );
        }
    }
}

fn config_path(name: &str) -> Option<PathBuf> {
    let dir = dirs::config_dir()?.join("gene-rs");
    std::fs::create_dir_all(&dir).ok()?;
    Some(dir.join(name))
}

fn load_list(name: &str) -> Vec<PathBuf> {
    config_path(name)
        .and_then(|p| std::fs::read_to_string(p).ok())
        .map(|s| s.lines().map(PathBuf::from).collect())
        .unwrap_or_default()
}

fn save_list(name: &str, list: &[PathBuf]) {
    if let Some(p) = config_path(name) {
        let text: Vec<String> = list.iter().map(|p| p.display().to_string()).collect();
        let _ = std::fs::write(p, text.join("\n"));
    }
}