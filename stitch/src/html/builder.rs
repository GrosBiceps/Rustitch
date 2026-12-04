//! Port of the behaviour of `HtmlGenerator.HtmlBuilder` / `XmlBuilder` (see HTML_PORT_NOTES.md).

use std::sync::atomic::{AtomicUsize, Ordering};

use crate::helper::html_encode;

/// Process wide `collapsible_counter` of HtmlBuilder.
pub static COLLAPSIBLE_COUNTER: AtomicUsize = AtomicUsize::new(0);

#[derive(Default, Clone)]
pub struct Html {
    buf: String,
    open: Vec<&'static str>,
}

fn heading(h: &str) -> String {
    if h.trim().is_empty() {
        String::new()
    } else {
        format!(" {}", h)
    }
}

impl Html {
    pub fn new() -> Html {
        Html::default()
    }

    /// `new HtmlBuilder(content)` (escaped)
    pub fn text(content: &str) -> Html {
        let mut h = Html::new();
        h.content(content);
        h
    }

    /// `new HtmlBuilder(tag, content)`
    pub fn tag(tag: &'static str, content: &str) -> Html {
        let mut h = Html::new();
        h.oac(tag, "", content);
        h
    }

    pub fn empty(&mut self, tag: &'static str, h: &str) {
        self.buf.push_str(&format!("<{}{}/>", tag, heading(h)));
    }

    pub fn open(&mut self, tag: &'static str, h: &str) {
        self.buf.push_str(&format!("<{}{}>", tag, heading(h)));
        self.open.push(tag);
    }

    pub fn close(&mut self, tag: &'static str) {
        let last = self
            .open
            .pop()
            .expect("Tried to close a tag while no tags are opened.");
        assert_eq!(last, tag, "Tried to close the wrong tag in XML generation.");
        self.buf.push_str(&format!("</{}>", tag));
    }

    /// `OpenAndClose(tag, heading, string)`
    pub fn oac(&mut self, tag: &'static str, h: &str, content: &str) {
        self.buf.push_str(&format!(
            "<{}{}>{}</{}>",
            tag,
            heading(h),
            html_encode(content),
            tag
        ));
    }

    /// `OpenAndClose(tag, heading, builder)`
    pub fn oac_html(&mut self, tag: &'static str, h: &str, content: &Html) {
        self.open(tag, h);
        self.add(content);
        self.close(tag);
    }

    pub fn content(&mut self, s: &str) {
        self.buf.push_str(&html_encode(s));
    }

    pub fn raw(&mut self, s: &str) {
        self.buf.push_str(s);
    }

    pub fn add(&mut self, other: &Html) {
        assert!(
            other.open.is_empty(),
            "Tried to get add another XML that has unclosed tags to this XML."
        );
        self.buf.push_str(&other.buf);
    }

    pub fn user_help(&mut self, title: &str, content: &Html) {
        self.buf.push_str(&format!(
            "<button type='button' class='user-help'><span class='mark'>?</span><div class='content'><h3>{}</h3>{}</div></button>",
            html_encode(title),
            content.as_str()
        ));
    }

    /// `TagWithHelp`: a non blank `extra` is dropped, a blank one becomes a single space (as in the library).
    pub fn tag_with_help(
        &mut self,
        tag: &'static str,
        title: &str,
        help: &Html,
        classes: Option<&str>,
        extra: &str,
    ) {
        let classes = classes
            .map(|c| format!(" class='{}'", c.trim()))
            .unwrap_or_default();
        let extra = if extra.trim().is_empty() {
            format!(" {}", extra.trim())
        } else {
            String::new()
        };
        self.buf.push_str(&format!(
            "<{}{}{}>{}",
            tag,
            classes,
            extra,
            html_encode(title)
        ));
        self.user_help(title, help);
        self.buf.push_str(&format!("</{}>", tag));
    }

    pub fn copy_data(&mut self, title: &str, help: Option<&Html>) {
        self.buf.push_str(&format!(
            "<button type='button' class='user-help copy-data'><span class='mark'>Copy Data</span><div class='content'><h3>{}</h3>{}<h4>Preview</h4><pre class='example'>Loading example...</pre><i>Click on the button to copy the data to your clipboard.</i></div></button>",
            html_encode(title),
            help.map(|h| h.as_str().to_string()).unwrap_or_default()
        ));
    }

    pub fn collapsible(&mut self, id: &str, name: &Html, content: &Html, open: bool) {
        let n = COLLAPSIBLE_COUNTER.fetch_add(1, Ordering::SeqCst) + 1;
        let text = format!("collapsible-{}", n);
        self.empty(
            "input",
            &format!(
                "type='checkbox' id='{}'{}",
                text,
                if open { " checked" } else { "" }
            ),
        );
        self.oac_html("label", &format!("for='{}'", text), name);
        self.open("div", &format!("class='collapsible' id='{}'", id));
        self.oac("div", "class='clear-fix'", "");
        self.add(content);
        self.close("div");
    }

    pub fn as_str(&self) -> &str {
        assert!(
            self.open.is_empty(),
            "Tried to get the XML string while some tags where not properly closed."
        );
        &self.buf
    }

    pub fn into_string(self) -> String {
        assert!(
            self.open.is_empty(),
            "Tried to get the XML string while some tags where not properly closed."
        );
        self.buf
    }
}

/// `HtmlBuilder.H(level)`
pub fn h(level: usize) -> &'static str {
    match level {
        1 => "h1",
        2 => "h2",
        3 => "h3",
        4 => "h4",
        5 => "h5",
        _ => "h6",
    }
}
