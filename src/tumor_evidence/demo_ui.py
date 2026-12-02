"""Shared presentation for the Streamlit demo."""

from html import escape

import streamlit as st

TEAL = "#087A70"
BLUE = "#2C65B1"
AMBER = "#A95320"
SLATE = "#53697C"


def hero(title: str, description: str, context: str) -> None:
    st.html(
        """
        <style>
        [data-testid="stMainBlockContainer"] { max-width: 82rem; padding-top: 4.25rem; }
        .te-hero {
            background: radial-gradient(ellipse at 98% 0%, #215c66 0%, transparent 54%),
                        linear-gradient(112deg, #13263d, #163d4c);
            border-radius: 1.15rem;
            padding: clamp(1.25rem, 3vw, 2.15rem);
            margin-bottom: .3rem;
        }
        .te-hero p { color: #e0edf4; margin: 0; max-width: 62ch; line-height: 1.6; }
        .te-hero .te-context {
            color: #a9efda; font-size: .83rem; font-weight: 650; letter-spacing: .035em;
            margin-bottom: .55rem;
        }
        .te-hero h1 {
            color: #fff; font-size: clamp(1.9rem, 3.4vw, 3.05rem); line-height: 1.1;
            letter-spacing: -.04em; padding: 0; margin: 0 0 .65rem; font-weight: 750;
        }
        [data-testid="stMetric"] {
            border: 1px solid color-mix(in srgb, currentColor 18%, transparent);
            border-radius: .75rem; padding: .7rem .9rem;
            background: color-mix(in srgb, currentColor 4%, transparent);
        }
        [data-testid="stMetricLabel"] p { font-weight: 550; }
        [data-testid="stMetricValue"] { font-size: clamp(1.25rem, 2.4vw, 1.85rem); }
        [data-testid="stExpander"] details { border-radius: .75rem; }
        [data-testid="stMultiSelectTagsContainer"] > span > span { background-color: #087A70; }
        [data-testid="stPageLink"] a { font-weight: 650; }
        [data-testid="stTabs"] [role="tab"] { font-weight: 600; }
        @media (max-width: 640px) {
            [data-testid="stMainBlockContainer"] { padding-top: 4rem; }
        }
        </style>
        """
        f"""
        <section class="te-hero">
          <p class="te-context">{escape(context)}</p>
          <h1>{escape(title)}</h1>
          <p>{escape(description)}</p>
        </section>
        """
    )


def read_guide(steps: tuple[tuple[str, str], ...], details: str) -> None:
    with st.expander("How to read this page", expanded=True, icon=":material/menu_book:"):
        for col, (title, description) in zip(st.columns(len(steps)), steps, strict=True):
            col.markdown(f"**{title}**  \n{description}")
        st.caption(details)


def appearance_help() -> None:
    st.sidebar.divider()
    st.sidebar.markdown("**Appearance**")
    st.sidebar.caption("Open ⋮ at the top right to choose **System**, **Light**, or **Dark**.")
