//! Port of `Reporting/HTMLReport/Common.cs` (`CommonPieces`).

use super::builder::Html;
use crate::read::Read;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AsideType {
    Read,
    Template,
    RecombinedTemplate,
}

pub fn aside_name(t: AsideType) -> &'static str {
    match t {
        AsideType::Read => "read",
        AsideType::Template => "template",
        AsideType::RecombinedTemplate => "recombined-template",
    }
}

/// `GetAsideIdentifier(metadata, human_visible)`
pub fn aside_identifier(meta: &Read, human: bool) -> String {
    if human || meta.escaped_identifier.is_empty() {
        meta.identifier.clone()
    } else {
        meta.escaped_identifier.clone()
    }
}

/// `GetLinkToFolder(target, location)`
pub fn link_to_folder(target: &[String], location: &[String]) -> String {
    let mut i = 0;
    while i < target.len() && i < location.len() {
        if target[i] != location[i] {
            break;
        }
        i += 1;
    }
    let mut pieces: Vec<String> =
        std::iter::repeat_n("..".to_string(), location.len() - i).collect();
    pieces.extend(target.iter().skip(i).cloned());
    format!("{}/", pieces.join("/"))
}

/// `GetAsideRawLink`
pub fn aside_raw_link(meta: &Read, t: AsideType, assets: &str, location: &[String]) -> String {
    let id = aside_identifier(meta, false);
    link_to_folder(
        &[assets.to_string(), format!("{}s", aside_name(t))],
        location,
    ) + &id.replace(':', "-")
        + ".html"
}

/// `GetAsideLinkHtml`
pub fn aside_link_html(
    meta: &Read,
    t: AsideType,
    assets: &str,
    location: &[String],
    target: &str,
) -> Html {
    let target = if target.is_empty() {
        String::new()
    } else {
        format!("#{}", target)
    };
    let mut html = Html::new();
    html.oac(
        "a",
        &format!(
            "href='{}{}' class='info-link {}-link' target='_blank'",
            aside_raw_link(meta, t, assets, location),
            target,
            aside_name(t)
        ),
        &aside_identifier(meta, true),
    );
    html
}

pub fn warning(title: &str, content: &str) -> String {
    format!("<div class=\"warning\"><h3>{}</h3>{}</div>", title, content)
}

pub fn template_high_decoy_warning() -> String {
    warning(
        "High decoy scores",
        "<p>The highest scoring decoy template scores at least 50% of the actual templates in template matching. Look into the Decoy segment for more details. </p>\n<p> Maybe the origin of this issue is one of the following:</p>\n<ul>\n<li><p>A sample with very high background noise, in that case the result should be thoroughly checked by hand. </p></li>\n<li><p>Incorrect segments chosen, the chosen segments should match the expected segments and species of the dataset.</p></li>\n</ul>",
    )
}

pub fn recombine_high_decoy_warning(name: &str) -> String {
    warning(
        "High decoy scores",
        &format!("<p>The highest scoring recombination decoy template scores at least 50% of the actual templates in recombination in \"{}\". </p>\n<p> Maybe the origin of this issue is one of the following: </p>\n<ul>\n<li><p>A sample with very high background noise, in that case the result should be thoroughly checked by hand. </p></li>\n<li><p>Incorrect segments chosen, the chosen segments should match the expected segments and species of the dataset.</p></li>\n</ul>", name),
    )
}

/// `CommonPieces.UserHelp` (string version, not escaped)
pub fn user_help_str(title: &str, content: &str) -> String {
    format!("<button type='button' class='user-help'><span class='mark'>?</span><div class='content'><h3>{}</h3><p>{}</p></div></button>", title, content)
}

/// `CommonPieces.TagWithHelp` (string version, same `extra` behaviour as the library)
pub fn tag_with_help_str(
    tag: &str,
    title: &str,
    help: &str,
    classes: Option<&str>,
    extra: &str,
) -> String {
    let classes = classes
        .map(|c| format!(" class='{}'", c.trim()))
        .unwrap_or_default();
    let extra = if extra.trim().is_empty() {
        format!(" {}", extra.trim())
    } else {
        String::new()
    };
    format!(
        "<{}{}{}>{}{}</{}>",
        tag,
        classes,
        extra,
        title,
        user_help_str(title, help),
        tag
    )
}

/// `CommonPieces.CopyData` (string version)
pub fn copy_data_str(title: &str, help: Option<&str>) -> String {
    let text = help.map(|h| format!("<p>{}</p>", h)).unwrap_or_default();
    format!("<button type='button' class='user-help copy-data'><span class='mark'>Copy Data</span><div class='content'><h3>{}</h3>{}<h4>Preview</h4><pre class='example'>Loading example...</pre><i>Click on the button to copy the data to your clipboard.</i></div></button>", title, text)
}
