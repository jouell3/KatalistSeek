"""Shared HTTP helper. One place for tests to inject a transport via `client`."""
from __future__ import annotations
import httpx


def get_json(url: str, params: dict | None = None,
             timeout: float = 10.0, client: httpx.Client | None = None) -> dict:
    owns = client is None
    client = client or httpx.Client(timeout=timeout, follow_redirects=True)
    try:
        resp = client.get(url, params=params)
        resp.raise_for_status()
        return resp.json()
    finally:
        if owns:
            client.close()


def post_json(url: str, json_body: dict,
              timeout: float = 120.0, client: httpx.Client | None = None) -> dict:
    owns = client is None
    client = client or httpx.Client(timeout=timeout, follow_redirects=True)
    try:
        resp = client.post(url, json=json_body)
        resp.raise_for_status()
        return resp.json()
    finally:
        if owns:
            client.close()


def get_text(url: str, params: dict | None = None,
             timeout: float = 30.0, client: httpx.Client | None = None) -> str:
    owns = client is None
    client = client or httpx.Client(timeout=timeout, follow_redirects=True)
    try:
        resp = client.get(url, params=params)
        resp.raise_for_status()
        return resp.text
    finally:
        if owns:
            client.close()


def post_form(url: str, data: dict,
              timeout: float = 30.0, client: httpx.Client | None = None) -> str:
    owns = client is None
    client = client or httpx.Client(timeout=timeout, follow_redirects=True)
    try:
        resp = client.post(url, data=data)  # httpx form-encodes a dict passed as data=
        resp.raise_for_status()
        return resp.text
    finally:
        if owns:
            client.close()
