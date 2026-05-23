import os
from dotenv import load_dotenv

load_dotenv()

APIFY_API_TOKEN = os.getenv("APIFY_API_TOKEN", "")
TELEGRAM_BOT_TOKEN = os.getenv("TELEGRAM_BOT_TOKEN", "")
TELEGRAM_CHAT_ID = os.getenv("TELEGRAM_CHAT_ID", "")
ANTHROPIC_API_KEY = os.getenv("ANTHROPIC_API_KEY", "")

# Apify actor for scraping useme.com
APIFY_ACTOR_ID = "apify/web-scraper"
USEME_JOBS_URL = "https://useme.com/pl/jobs/"

KEEP_KEYWORDS = [
    "strona www",
    "stworzenie strony",
    "strona internetowa",
    "sklep internetowy",
    "e-commerce",
    "ecommerce",
    "landing page",
    "wordpress",
    "webflow",
    "wix",
    "zlecenie",
    "projekt",
    "potrzebuję",
]

EXCLUDE_KEYWORDS = [
    "stała współpraca",
    "długoterminowa",
    "na stałe",
    "praca zdalna",
    "miesięcznie",
    "miesięczne wynagrodzenie",
    "junior developer",
    "senior developer",
    "dołącz do zespołu",
    "join our team",
]

SCORE_PROFILE = """
Our capabilities:
- Company websites (WordPress, Elementor, custom HTML/CSS)
- Landing pages
- Simple e-commerce (WooCommerce, Shopify)
- Frontend development (React, basic)
- Website redesigns

Score 8–10: Simple company website, landing page, WordPress — we can do this today
Score 5–7: E-commerce or custom functionality — doable but check scope
Score 1–4: Full-stack app, backend heavy, long-term employment — skip
"""
