#!/usr/bin/env python3
"""Small, foreground-only DuIvy article workbench (Linux, Python 3.10+)."""

import argparse
import base64
import errno
import hashlib
import importlib.util
import ipaddress
import json
import os
import re
import secrets
import stat
import subprocess
import sys
import threading
import time
from contextlib import ExitStack, contextmanager
from datetime import date
from html import escape, unescape
from html.parser import HTMLParser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from socketserver import TCPServer
from urllib.parse import parse_qs, unquote, urlsplit


HERE = Path(__file__).resolve().parent
ARTICLES = HERE.parents[1] / "Articles"
MARKDOWN_LIMIT = 2 * 1024 * 1024
REQUEST_LIMIT = 6 * MARKDOWN_LIMIT + 8192
HTML_LIMIT = 48 * 1024 * 1024
IMAGE_LIMIT = 16 * 1024 * 1024
ALL_IMAGES_LIMIT = 32 * 1024 * 1024
DIR_FLAGS = os.O_RDONLY | os.O_NOFOLLOW | os.O_DIRECTORY
FILE_FLAGS = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
MISSING_DIR = (errno.ENOENT, errno.ENOTDIR, errno.ELOOP)
BAD_ESCAPE = re.compile(r"%(?![0-9a-fA-F]{2})")
ARTICLE_ID = re.compile(r"([0-9]{4})([0-9]{2})([0-9]{2})[-_](.+)")


class Problem(Exception):
    def __init__(self, status, message):
        super().__init__(message)
        self.status = status


def conflict():
    return Problem(409, "文件在磁盘上已变动。请保留未保存的内容，再重新载入核对。")


def safe_name(name):
    return (bool(name) and name.isprintable() and not name.startswith(".")
            and name.casefold() != "_raw" and "/" not in name and "\\" not in name)


def article_name(name):
    match = ARTICLE_ID.fullmatch(name) if safe_name(name) else None
    if not match or not match[4].strip():
        return False
    try:
        date(*map(int, match.groups()[:3]))
    except ValueError:
        return False
    return True


def html_name(name):
    return safe_name(name) and name.lower().endswith(".html")


def decode_segment(segment):
    if BAD_ESCAPE.search(segment):
        raise ValueError("bad URL escape")
    return unquote(segment, encoding="utf-8", errors="strict")


@contextmanager
def open_directory(name, parent=None):
    try:
        fd = os.open(name, DIR_FLAGS, dir_fd=parent)
    except OSError as exc:
        if exc.errno in MISSING_DIR:
            raise Problem(404, "目录不存在或不是普通目录。") from None
        raise
    try:
        yield fd
    finally:
        os.close(fd)


def file_stat(parent, name):
    try:
        return os.stat(name, dir_fd=parent, follow_symlinks=False)
    except FileNotFoundError:
        return None


def regular(info):
    # Reject hard links as well; outside files must not be exposed via aliases.
    return info is not None and stat.S_ISREG(info.st_mode) and info.st_nlink == 1


def stamp(info):
    if info is None:
        return None
    return (info.st_dev, info.st_ino, info.st_mode, info.st_nlink, info.st_size,
            info.st_mtime_ns, info.st_ctime_ns)


def same_inode(left, right):
    return left is not None and right is not None and os.path.samestat(left, right)


def read_file(parent, name, limit):
    """Read one bounded, stable regular file relative to a pinned directory."""
    observed = file_stat(parent, name)
    if not regular(observed):
        return None
    try:
        fd = os.open(name, FILE_FLAGS, dir_fd=parent)
    except OSError as exc:
        if exc.errno in MISSING_DIR:
            raise conflict() from None
        raise
    with os.fdopen(fd, "rb") as stream:
        current = os.fstat(fd)
        if stamp(current) != stamp(observed):
            raise conflict()
        if current.st_size > limit:
            raise Problem(413, "文件超过工作台处理大小上限。")
        data = stream.read(limit + 1)
        if len(data) > limit:
            raise Problem(413, "文件超过工作台处理大小上限。")
        if stamp(os.fstat(fd)) != stamp(observed) or stamp(file_stat(parent, name)) != stamp(observed):
            raise conflict()
    return data, current


def atomic_replace(parent, name, data, previous, validate):
    """Stage next to the destination; leave the old file alone until commit."""
    temporary = ".duivy-workbench-" + os.urandom(12).hex() + ".tmp"
    fd = os.open(temporary, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW,
                 0o600, dir_fd=parent)
    created = os.fstat(fd)
    committed = False
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)
            stream.flush()
            if previous is not None:
                os.fchmod(fd, stat.S_IMODE(previous.st_mode))
            os.fsync(fd)
            staged = os.fstat(fd)
            validate()
            if (stamp(file_stat(parent, temporary)) != stamp(staged)
                    or stamp(file_stat(parent, name)) != stamp(previous)):
                raise conflict()
            os.replace(temporary, name, src_dir_fd=parent, dst_dir_fd=parent)
            committed = True
        return staged.st_mtime_ns
    finally:
        if not committed and same_inode(created, file_stat(parent, temporary)):
            try:
                os.unlink(temporary, dir_fd=parent)
            except FileNotFoundError:
                pass


def markdown_text(data):
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise Problem(422, "Markdown 文件不是 UTF-8 编码。") from None


def revision(data):
    return hashlib.sha256(data).hexdigest()


FENCE = re.compile(r"^ {0,3}(`{3,}|~{3,})(.*)$")
HEADING = re.compile(r"^ {0,3}(#{1,6})(?:[ \t]+(.*)|$)")


def prose_lines(markdown):
    """Ignore fenced examples and HTML comments when inspecting headings."""
    fence, in_comment = None, False
    for line in markdown.splitlines():
        match = FENCE.match(line) if not in_comment else None
        if fence is not None:
            if match and match[1].startswith(fence) and not match[2].strip():
                fence = None
            continue
        if match:
            fence = match[1]
            continue
        chunks = []
        while line:
            if in_comment:
                _, end, line = line.partition("-->")
                if not end:
                    break
                in_comment = False
            else:
                text, start, line = line.partition("<!--")
                chunks.append(text)
                in_comment = bool(start)
        yield "".join(chunks)


def heading_text(match):
    return re.sub(r"[ \t]+#+[ \t]*$", "", match[2] or "").strip()


def title_of(article_id, markdown):
    if markdown:
        for line in prose_lines(markdown):
            match = HEADING.fullmatch(line)
            if match and match[1] == "#" and heading_text(match):
                return heading_text(match)
    return article_id


PLACEHOLDER = re.compile(
    r"(?:TODO\b.*|TBD\b.*|TBA\b.*|placeholder\b.*|coming soon|to be (?:written|filled|added).*|"
    r"n/?a|x{2,}|略|暂无|无|未完成|占位.*|待(?:作者|本人|补|填|写|续|更新|完成|定稿).*|"
    r"(?:(?:此处|这里)?(?:由|请))?(?:作者|本人|杜若)(?:本人|自行|稍后|后续)?(?:补充|补写|填写|撰写).*)",
    re.IGNORECASE,
)


def has_others(markdown):
    inside = False
    for line in prose_lines(markdown):
        match = HEADING.fullmatch(line)
        if match:
            if inside and len(match[1]) <= 2:
                return False
            inside = inside or (match[1] == "##" and heading_text(match) == "Others")
            continue
        if not inside or line.startswith(("    ", "\t")):
            continue
        if re.match(r"^ {0,3}\[[^\]]+\]:", line):
            continue
        text = re.sub(r"!\[[^\]]*\](?:\((?:[^()]|\([^()]*\))*\)|\[[^\]]*\])?", "", line)
        text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)
        text = unescape(re.sub(r"<[^>]*>", "", text)).strip(" \t*_`#>-[]()（）:：。！？!?.…—~")
        if any(char.isalpha() for char in text) and not PLACEHOLDER.fullmatch(text):
            return True
    return False


def attrs_html(attrs):
    return "".join(f' {key}="{escape(value, quote=True)}"' for key, value in attrs if value is not None)


IMAGE_ATTRS = {"src", "alt", "class", "id", "style", "title", "width", "height", "loading", "decoding"}
EXTRA_IMAGE_SOURCES = {"srcset", "data-src", "data-srcset", "lowsrc", "dynsrc"}
RASTER_EXTENSIONS = {".png", ".jpg", ".jpeg", ".gif", ".webp", ".bmp"}
DATA_IMAGE = re.compile(r"data:image/(?:png|jpe?g|gif|webp|bmp);base64,", re.IGNORECASE)


def image_mime(extension, data):
    if extension == ".png" and data.startswith(b"\x89PNG\r\n\x1a\n") and data[12:16] == b"IHDR":
        return "image/png"
    if extension in {".jpg", ".jpeg"} and data.startswith(b"\xff\xd8\xff"):
        return "image/jpeg"
    if extension == ".gif" and len(data) >= 13 and data.startswith((b"GIF87a", b"GIF89a")):
        return "image/gif"
    if extension == ".webp" and data[:4] == b"RIFF" and data[8:12] == b"WEBP" and data[12:16] in (b"VP8 ", b"VP8L", b"VP8X"):
        return "image/webp"
    if extension == ".bmp" and len(data) >= 26 and data.startswith(b"BM") and 14 <= int.from_bytes(data[10:14], "little") < len(data):
        return "image/bmp"
    return None


def preview_image_parts(source):
    if not source or not source.isprintable() or len(source) > 2048 or "?" in source or "#" in source:
        raise ValueError
    if len(source) >= 2 and source[0] in "\"'" and source[-1] == source[0]:
        source = source[1:-1]
    parts = [decode_segment(piece) for piece in source.split("/")]
    if (len(parts) > 16 or parts[-1] == "."
            or any(not piece or not piece.isprintable() or any(c in piece for c in "/\\:")
                   or (piece.startswith(".") and piece != ".") for piece in parts)):
        raise ValueError
    return [piece for piece in parts if piece != "."]


def read_image(article_fd, source, number, remaining, *, preview=False):
    prefix = f"第 {number} 张图片："
    if preview:
        try:
            parts = preview_image_parts(source)
        except ValueError:
            raise Problem(422, prefix + "请使用当前文章目录内的相对图片路径。") from None
    else:
        try:
            if not source or len(source) > 2048 or "?" in source or "#" in source:
                raise ValueError
            parts = [decode_segment(piece) for piece in source.strip().split("/")]
        except ValueError:
            raise Problem(422, prefix + "请使用 figures/ 内的相对图片路径。") from None
        if any(piece.casefold() == "_raw" for piece in parts):
            raise Problem(422, prefix + "仍引用 _raw；请先把最终配图归集到 figures/ 并更新正文。")
        if (not 2 <= len(parts) <= 16 or parts[0] != "figures"
                or any(not safe_name(piece) or ":" in piece for piece in parts)):
            raise Problem(422, prefix + "只支持 figures/ 内的相对路径，不接受绝对路径、远程地址或越界路径。")
    extension = Path(parts[-1]).suffix.lower()
    if extension not in RASTER_EXTENSIONS:
        raise Problem(422, prefix + "仅支持 PNG、JPEG、GIF、WebP、BMP 栅格图。")
    try:
        with ExitStack() as stack:
            folder = article_fd
            for piece in parts[:-1]:
                folder = stack.enter_context(open_directory(piece, folder))
            found = read_file(folder, parts[-1], min(IMAGE_LIMIT, remaining))
    except Problem as exc:
        if exc.status == 404:
            found = None
        elif exc.status == 413:
            raise Problem(413, prefix + "单图或所有内嵌图片已超过大小上限。") from None
        else:
            raise
    if found is None:
        raise Problem(422, prefix + "文件不存在或不是无链接的普通图片。")
    data, _ = found
    mime = image_mime(extension, data)
    if mime is None:
        if preview:
            return None, len(data)  # Count bytes read even for an invalid image.
        raise Problem(422, prefix + "文件头与图片扩展名不匹配。")
    return f"data:{mime};base64,{base64.b64encode(data).decode('ascii')}", len(data)


class EmbedImages(HTMLParser):
    """Replace parsed img nodes only; do not reserialize the renderer's text."""

    def __init__(self, markup, article_fd, *, preview=False):
        super().__init__(convert_charrefs=False)
        self.article_fd = article_fd
        self.preview = preview
        self.starts = [0] + [match.end() for match in re.finditer("\n", markup)]
        self.replacements = []
        self.remaining = ALL_IMAGES_LIMIT
        self.feed(markup)
        self.close()

    def handle_starttag(self, tag, attrs):
        if not self.preview and tag in {"picture", "source"}:
            raise Problem(422, "导出仅支持单一 src 的图片，不支持 picture 或 source。")
        if tag != "img":
            return
        number = len(self.replacements) + 1
        replacement = "<span>[图片不可预览]</span>"  # No user-supplied alt text or path.
        try:
            if number > 128:
                raise Problem(413, "图片数量超过工作台处理上限。")
            fields = dict(attrs)
            if len(fields) != len(attrs) or fields.keys() & EXTRA_IMAGE_SOURCES:
                raise Problem(422, f"第 {number} 张图片包含重复属性或备用图片地址；请只使用一个 src。")
            src, size = read_image(self.article_fd, fields.get("src"), number, self.remaining,
                                   preview=self.preview)
            self.remaining -= size
            if src is not None:
                fields["src"] = src
                safe_attrs = ((key, value) for key, value in fields.items() if key in IMAGE_ATTRS)
                replacement = "<img" + attrs_html(safe_attrs) + "/>"
        except (Problem, OSError):
            if not self.preview:
                raise
        raw = self.get_starttag_text()
        line, column = self.getpos()
        start = self.starts[line - 1] + column
        self.replacements.append((start, start + len(raw), replacement))

    def result(self, markup):
        result, previous = [], 0
        for start, end, replacement in self.replacements:
            result.extend((markup[previous:start], replacement))
            previous = end
        result.append(markup[previous:])
        return "".join(result)


PREVIEW_TAGS = frozenset(
    "html head title body style main article header footer section div span p br hr wbr h1 h2 h3 h4 h5 h6 "
    "a strong b em i s u del ins small sub sup mark blockquote pre code kbd samp figure figcaption img "
    "table caption colgroup col thead tbody tfoot tr td th dl dt dd ol ul li".split()
)
PREVIEW_VOID = frozenset({"br", "hr", "wbr", "img", "col"})
PREVIEW_ATTRS = {"class", "id", "title", "style", "lang", "dir", "align", "width", "height",
                 "start", "colspan", "rowspan", "span", "alt"}


def preview_link(value):
    if not value or not value.isprintable() or "\\" in value:
        return False
    if value.startswith("#"):
        return True
    try:
        url = urlsplit(value)
        return url.scheme in {"http", "https"} and bool(url.hostname) and url.username is None
    except ValueError:
        return False


class PreviewHTML(HTMLParser):
    """Restrict old HTML to presentation markup, in addition to the HTTP CSP."""

    def __init__(self, markup):
        super().__init__(convert_charrefs=True)
        self.parts = ["<!doctype html>"]
        self.raw_tag = None
        self.feed(markup)
        self.close()

    def handle_starttag(self, tag, attrs):
        if tag in {"script", "style"}:
            self.raw_tag = tag
        if tag == "meta" and dict(attrs).get("name") == "viewport":
            self.parts.append('<meta name="viewport" content="width=device-width, initial-scale=1.0">')
        if tag in PREVIEW_TAGS:
            safe_attrs = ((key, value) for key, value in attrs if key in PREVIEW_ATTRS
                          or (tag == "img" and key == "src" and value and DATA_IMAGE.match(value))
                          or (tag == "a" and key == "href" and preview_link(value)))
            self.parts.append("<" + tag + attrs_html(safe_attrs) + ">")

    def handle_endtag(self, tag):
        if tag == self.raw_tag:
            self.raw_tag = None
        if tag in PREVIEW_TAGS and tag not in PREVIEW_VOID:
            self.parts.append(f"</{tag}>")

    def handle_data(self, data):
        if self.raw_tag == "style":
            # Do not let alternate HTML end-tag syntax break out of CSS text.
            self.parts.append(data.replace("<", r"\3c "))
        elif self.raw_tag != "script":
            self.parts.append(escape(data, quote=False))


def sanitize_preview(data):
    try:
        rendered = PreviewHTML(data.decode("utf-8-sig", errors="replace"))
    except (AssertionError, ValueError):
        raise Problem(422, "该 HTML 无法安全预览。") from None
    return "".join(rendered.parts)


ARCHIVE_SCROLLBAR_STYLE = """<style>
html {
  --duivy-preview-thumb: transparent;
  scrollbar-gutter: stable;
  scrollbar-color: var(--duivy-preview-thumb) transparent !important;
}
html:hover, html:focus-within { --duivy-preview-thumb: #827c8f; }
html:focus-visible { --duivy-preview-thumb: #827c8f; }
@media (forced-colors: active) {
  html { scrollbar-color: auto !important; scrollbar-width: auto !important; }
}
@supports not (scrollbar-color: auto) {
  html::-webkit-scrollbar, html::-webkit-scrollbar-track,
  html::-webkit-scrollbar-corner { background: transparent; }
  html::-webkit-scrollbar-thumb { background: var(--duivy-preview-thumb); }
  @media (forced-colors: active) {
    html::-webkit-scrollbar, html::-webkit-scrollbar-track,
    html::-webkit-scrollbar-corner, html::-webkit-scrollbar-thumb { all: revert; }
  }
}
</style>"""


class Workbench:
    def __init__(self, converter):
        self.converter = converter
        self.renderer = None
        self.write_lock = threading.Lock()

    @contextmanager
    def article(self, article_id):
        if not article_name(article_id):
            raise Problem(404, "文章不存在。")
        with open_directory(ARTICLES) as root, open_directory(article_id, root) as folder:
            yield root, folder

    @staticmethod
    def html_files(folder):
        with os.scandir(folder) as entries:
            return sorted(entry.name for entry in entries if html_name(entry.name)
                          and regular(file_stat(folder, entry.name)))

    @staticmethod
    def legacy_markdown(folder):
        source = read_file(folder, "README.md", MARKDOWN_LIMIT)
        return markdown_text(source[0]) if source is not None else None

    def list_articles(self):
        result = []
        with open_directory(ARTICLES) as root:
            with os.scandir(root) as entries:
                names = sorted((e.name for e in entries if article_name(e.name)
                                and e.is_dir(follow_symlinks=False)), reverse=True)
            for name in names:
                try:
                    with open_directory(name, root) as folder:
                        present = regular(file_stat(folder, "article.md"))
                        try:
                            source = read_file(folder, "article.md", MARKDOWN_LIMIT) if present else None
                            text = markdown_text(source[0]) if source else self.legacy_markdown(folder)
                            title = title_of(name, text)
                        except (Problem, OSError):
                            title = name
                        result.append({"id": name, "title": title, "has_article": present,
                                       "has_outline": regular(file_stat(folder, "outline.md")),
                                       "html": self.html_files(folder)})
                except Problem as exc:
                    if exc.status != 404:
                        raise
        return {"articles": result}

    def detail(self, article_id, folder, source):
        data, info = source if source is not None else (None, None)
        markdown = markdown_text(data) if data is not None else self.legacy_markdown(folder)
        output = file_stat(folder, "wechat.html")
        return {"id": article_id, "title": title_of(article_id, markdown), "markdown": markdown,
                "revision": revision(data) if data is not None else None,
                "html": self.html_files(folder), "has_outline": regular(file_stat(folder, "outline.md")),
                "stale": info is not None and regular(output) and output.st_mtime_ns < info.st_mtime_ns}

    def article_data(self, article_id, outline=False):
        with self.article(article_id) as (_, folder):
            if outline:
                source = read_file(folder, "outline.md", MARKDOWN_LIMIT)
                if source is None:
                    raise Problem(404, "没有可读取的 outline.md。")
                return {"markdown": markdown_text(source[0])}
            return self.detail(article_id, folder, read_file(folder, "article.md", MARKDOWN_LIMIT))

    def preview(self, article_id, filename):
        if not html_name(filename):
            raise Problem(404, "预览文件不存在。")
        with self.article(article_id) as (_, folder):
            found = read_file(folder, filename, HTML_LIMIT)
        if found is None:
            raise Problem(404, "预览文件不存在。")
        # A trailing style works for old fragments and follows existing styles.
        return (sanitize_preview(found[0]) + ARCHIVE_SCROLLBAR_STYLE).encode("utf-8")

    def draft_preview(self, article_id, payload):
        if set(payload) != {"markdown"} or not isinstance(payload["markdown"], str):
            raise Problem(400, "请求须仅包含字符串 markdown。")
        markdown = payload["markdown"]
        try:
            size = len(markdown.encode("utf-8"))
        except UnicodeEncodeError:
            raise Problem(400, "Markdown 含无法编码为 UTF-8 的字符。") from None
        if size > MARKDOWN_LIMIT:
            raise Problem(413, "Markdown 超过 2 MiB 上限。")
        # Serialize renderer loading and use with final export, but never save a draft.
        with self.write_lock, self.article(article_id) as (_, folder):
            if not regular(file_stat(folder, "article.md")):
                raise Problem(404, "没有可预览的 article.md；旧文不支持草稿预览。")
            data = self.render(folder, markdown, preview=True)
        return {"html": sanitize_preview(data)}

    def render(self, article_fd, markdown, *, preview=False):
        if self.renderer is None:
            try:
                if self.converter.suffix != ".py":
                    raise ValueError
                spec = importlib.util.spec_from_file_location("_duivy_wechat_renderer", self.converter)
                if spec is None or spec.loader is None:
                    raise ValueError
                module = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(module)
                self.renderer = module.WeChatHTMLConverter
            except ImportError:
                raise Problem(503, "导出依赖不可用；请检查启动所用 Python 的 Markdown、BeautifulSoup 和 cssutils。") from None
            except OSError:
                raise Problem(503, "缺少或无法读取本地杜艾维转换器；请检查技能路径或 --converter 设置。") from None
            except (AttributeError, SyntaxError, ValueError):
                raise Problem(503, "未能载入本地杜艾维转换器，请检查转换器配置。") from None

        class SafeConverter(self.renderer):
            def _embed_local_images(self, html, base_dir=None):
                # Never call the original method: it accepts arbitrary paths.
                return EmbedImages(html, article_fd, preview=preview).result(html)

        try:
            converter = SafeConverter(theme="duivy")
            normalized = markdown.replace("\r\n", "\n").replace("\r", "\n")
            body = converter.convert(normalized, body_only=True)
            output = converter._wrap_preview_document(body, 677).encode("utf-8")
        except Problem:
            raise
        except ImportError:
            raise Problem(503, "导出依赖不可用；请检查启动所用的 Python 环境。") from None
        except Exception:
            raise Problem(422, "转换失败，原有 HTML 未改动；请检查稿件和本地转换器。") from None
        if len(output) > HTML_LIMIT:
            raise Problem(413, "生成的 HTML 超过工作台处理大小上限。")
        return output

    def modify(self, article_id, action, payload):
        key = "markdown" if action == "save" else "confirmed"
        if set(payload) != {key, "revision"} or not isinstance(payload["revision"], str):
            raise Problem(400, "请求需要当前版本和本操作对应的字段。")
        if action == "save" and not isinstance(payload[key], str):
            raise Problem(400, "markdown 必须为字符串。")
        if action == "export" and payload[key] is not True:
            raise Problem(400, "须由作者明确确认全文定稿后才能导出。")

        with self.write_lock, self.article(article_id) as (root, folder):
            current = read_file(folder, "article.md", MARKDOWN_LIMIT)
            if current is None:
                raise Problem(404, "没有可编辑的 article.md；旧文只读，不能保存或导出。")
            raw, info = current
            if revision(raw) != payload["revision"]:
                raise conflict()
            detail = self.detail(article_id, folder, current)
            previous_html = file_stat(folder, "wechat.html")

            def still_current():
                if (not same_inode(file_stat(None, ARTICLES), os.fstat(root))
                        or not same_inode(file_stat(root, article_id), os.fstat(folder))):
                    raise conflict()
                latest = read_file(folder, "article.md", MARKDOWN_LIMIT)
                if latest is None or stamp(latest[1]) != stamp(info) or latest[0] != raw:
                    raise conflict()

            if action == "save":
                text = payload[key]
                try:
                    new = text.encode("utf-8")
                except UnicodeEncodeError:
                    raise Problem(400, "Markdown 含无法保存为 UTF-8 的字符。") from None
                if raw.startswith(b"\xef\xbb\xbf") and not new.startswith(b"\xef\xbb\xbf"):
                    new = b"\xef\xbb\xbf" + new
                if len(new) > MARKDOWN_LIMIT:
                    raise Problem(413, "Markdown 超过 2 MiB 上限。")
                if new != raw:
                    text = markdown_text(new)
                    modified = atomic_replace(folder, "article.md", new, info, still_current)
                    detail.update(title=title_of(article_id, text), markdown=text, revision=revision(new),
                                  stale=regular(previous_html) and previous_html.st_mtime_ns < modified)
            else:
                if not has_others(detail["markdown"]):
                    raise Problem(422, "## Others 尚无正文或仅含占位文字；请作者补写该部分和结尾。")
                if previous_html is not None and not regular(previous_html):
                    raise Problem(409, "现有 wechat.html 不是无链接的普通文件，不能覆盖。")
                data = self.render(folder, detail["markdown"])
                modified = atomic_replace(folder, "wechat.html", data, previous_html, still_current)
                detail.update(html=sorted(set(detail["html"]) | {"wechat.html"}), stale=modified < info.st_mtime_ns)
            return detail


LOGIN_PAGE = """<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>杜艾维工作台</title>
</head>
<body>
  <p id="status" role="status"></p>
  <noscript>请启用 JavaScript 后重新打开启动终端中的完整链接。</noscript>
  <script nonce="LOGIN_NONCE">
    (async () => {
      const status = document.getElementById("status");
      const token = new URLSearchParams(location.hash.slice(1)).get("token");
      // The fragment never reaches the HTTP request URL. Clear it before the exchange.
      history.replaceState(null, "", "/");
      if (token) {
        status.textContent = "正在验证工作台链接…";
        try {
          const response = await fetch("/login", {
            method: "POST", body: new URLSearchParams({ token }),
            mode: "same-origin", credentials: "same-origin", redirect: "error", cache: "no-store"
          });
          if (response.status === 204) return location.reload();
        } catch {
          status.textContent = "无法连接工作台，请检查服务后重新打开终端中的链接。";
          return;
        }
      }
      status.textContent = "链接无效或已过期，请打开启动终端中的最新完整链接。";
    })();
  </script>
</body>
</html>"""


class Handler(BaseHTTPRequestHandler):
    timeout = 10
    server_version = "DuIvyWorkbench"
    sys_version = ""

    def log_message(self, format, *args):
        # Do not put URLs, article names or untrusted headers in terminal logs.
        pass

    def respond(self, status, data, content_type, csp=None, referrer="same-origin", *, headers=()):
        self.close_connection = True
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        if status != 204:
            self.send_header("Content-Length", str(len(data)))
        self.send_header("Connection", "close")
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", referrer)
        self.send_header("X-DNS-Prefetch-Control", "off")
        if csp is not None:
            self.send_header("Content-Security-Policy", csp)
        for name, value in headers:
            self.send_header(name, value)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(data)

    def json_response(self, status, result):
        data = json.dumps(result, ensure_ascii=False).encode("utf-8")
        self.respond(status, data, "application/json; charset=utf-8")

    def send_error(self, code, message=None, explain=None):
        self.json_response(code, {"error": "HTTP 请求不受支持或格式不正确。"})

    def read_body(self, content_type, limit):
        if self.headers.get_all("Transfer-Encoding") or self.headers.get_all("Expect"):
            raise Problem(400, "不支持该请求的传输方式。")
        types = self.headers.get_all("Content-Type", [])
        if (len(types) != 1 or self.headers.get_content_type() != content_type
                or self.headers.get_content_charset() not in {None, "utf-8"}):
            raise Problem(415, f"需要 UTF-8 {content_type} 请求。")
        lengths = self.headers.get_all("Content-Length", [])
        if not lengths:
            raise Problem(411, "需要 Content-Length。")
        if len(lengths) != 1 or not re.fullmatch(r"[0-9]+", lengths[0]):
            raise Problem(400, "Content-Length 无效。")
        digits = lengths[0].lstrip("0") or "0"
        if len(digits) > len(str(limit)) or int(digits) > limit:
            raise Problem(413, "请求体太大。")
        remaining = int(digits)
        deadline = time.monotonic() + self.timeout
        raw = bytearray()
        try:
            while remaining:
                seconds = deadline - time.monotonic()
                if seconds <= 0:
                    raise TimeoutError
                self.connection.settimeout(seconds)
                chunk = self.rfile.read1(min(remaining, 65536))
                if not chunk:
                    raise Problem(400, "请求体不完整。")
                raw.extend(chunk)
                remaining -= len(chunk)
            return raw
        finally:
            self.connection.settimeout(self.timeout)

    def read_json(self):
        raw = self.read_body("application/json", REQUEST_LIMIT)
        try:
            payload = json.loads(raw.decode("utf-8"))
        except (ValueError, RecursionError):
            raise Problem(400, "请求体不是有效的 JSON。") from None
        if not isinstance(payload, dict):
            raise Problem(400, "请求体必须是 JSON 对象。")
        return payload

    def login_page(self):
        nonce = secrets.token_urlsafe(16)
        page = LOGIN_PAGE.replace("LOGIN_NONCE", nonce).encode("utf-8")
        csp = (f"default-src 'none'; script-src 'nonce-{nonce}'; connect-src 'self'; "
               "base-uri 'none'; form-action 'none'; frame-ancestors 'none'")
        self.respond(200, page, "text/html; charset=utf-8", csp)

    def login(self):
        raw = self.read_body("application/x-www-form-urlencoded", 1024)
        fields = parse_qs(raw.decode("ascii"), max_num_fields=1)
        token = fields.get("token", [""])[0]
        if not token.isascii() or not secrets.compare_digest(token, self.server.access_token):
            raise Problem(401, "登录链接无效或已过期。")
        cookie = f"{self.server.session_cookie}; Path=/; HttpOnly; SameSite=Strict"
        self.respond(204, b"", "text/plain", headers=(("Set-Cookie", cookie),))

    def authenticated(self):
        for header in self.headers.get_all("Cookie", []):
            for part in header.split(";"):
                pair = part.strip()
                if pair.isascii() and secrets.compare_digest(pair, self.server.session_cookie):
                    return True
        return False

    def get_route(self, parts):
        workbench = self.server.workbench
        if parts == []:
            with open_directory(HERE) as folder:
                found = read_file(folder, "index.html", MARKDOWN_LIMIT)
            if found is None:
                raise Problem(503, "工作台页面不可用。")
            return found[0], "frame-ancestors 'none'; base-uri 'none'; form-action 'none'"
        if parts == ["api", "articles"]:
            return workbench.list_articles(), None
        if parts[:2] == ["api", "articles"]:
            if len(parts) == 3 or (len(parts) == 4 and parts[3] == "outline"):
                return workbench.article_data(decode_segment(parts[2]), outline=len(parts) == 4), None
        if len(parts) == 3 and parts[0] == "preview":
            data = workbench.preview(decode_segment(parts[1]), decode_segment(parts[2]))
            csp = ("sandbox; default-src 'none'; img-src data:; style-src 'unsafe-inline'; "
                   f"base-uri 'none'; form-action 'none'; frame-ancestors {self.server.origin}")
            return data, csp
        raise Problem(404, "没有该路由。")

    def route(self, write=False):
        try:
            if self.request_version not in {"HTTP/1.0", "HTTP/1.1"}:
                raise Problem(400, "仅支持 HTTP/1.0 和 HTTP/1.1。")
            hosts = self.headers.get_all("Host", [])
            if len(hosts) != 1 or hosts[0] not in self.server.hosts:
                raise Problem(403, "Host 与工作台监听地址不符。")
            raw = self.path
            if (not raw.isascii() or not raw.startswith("/") or raw != self.requestline.split()[1]
                    or "#" in raw):
                raise Problem(404, "没有该路由。")
            path, query_present, query = raw.partition("?")
            parts = path[1:].split("/") if path != "/" else []
            if query_present and (write or len(parts) != 3 or parts[0] != "preview"
                                  or not re.fullmatch(r"v=[0-9]{1,20}", query)):
                raise Problem(404, "没有该路由。")
            login = parts == ["login"]
            if login and not write:
                return self.login_page()
            if not login and not self.authenticated():
                raise Problem(401, "拒绝访问。请在新标签页打开启动终端中的最新完整链接，再重试。")
            if write:
                if self.headers.get_all("Origin", []) != [self.server.origin]:
                    raise Problem(403, "写操作只接受工作台自身的 Origin。")
                if login:
                    return self.login()
                if (len(parts) != 4 or parts[:2] != ["api", "articles"]
                        or parts[3] not in {"save", "export", "draft-preview"}):
                    raise Problem(404, "没有该路由。")
                article_id = decode_segment(parts[2])
                payload = self.read_json()
                if parts[3] == "draft-preview":
                    result = self.server.workbench.draft_preview(article_id, payload)
                else:
                    result = self.server.workbench.modify(article_id, parts[3], payload)
                csp = None
            else:
                result, csp = self.get_route(parts)
        except Problem as exc:
            self.json_response(exc.status, {"error": str(exc)})
        except TimeoutError:
            self.json_response(408, {"error": "请求超时。"})
        except ValueError:
            self.json_response(400, {"error": "路径或请求数据格式无效。"})
        except Exception:
            self.json_response(500, {"error": "工作台无法完成该操作，请检查本地文件和权限。"})
        else:
            if isinstance(result, bytes):
                referrer = "no-referrer" if parts[0:1] == ["preview"] else "same-origin"
                self.respond(200, result, "text/html; charset=utf-8", csp, referrer=referrer)
            else:
                self.json_response(200, result)

    def do_GET(self):
        self.route()

    def do_POST(self):
        self.route(write=True)


class Server(ThreadingHTTPServer):
    daemon_threads = False  # Let an in-progress atomic update finish at shutdown.

    def __init__(self, address, allow_client, workbench):
        self.allow_client = allow_client
        self.workbench = workbench
        # Keep both secrets in memory for this run. Never reuse the login token as a cookie.
        self.access_token = secrets.token_urlsafe(32)
        super().__init__(address, Handler)
        address, port = self.server_address
        self.session_cookie = f"duivy_session_{port}={secrets.token_urlsafe(32)}"
        authority = f"{address}:{port}"
        self.hosts = {authority, address} if port == 80 else {authority}
        self.origin = "http://" + (address if port == 80 else authority)

    def server_bind(self):
        # HTTPServer otherwise reverse-resolves the explicitly configured IP.
        TCPServer.server_bind(self)

    def verify_request(self, request, client_address):
        # Use the socket peer, never HTTP forwarding headers.
        return self.allow_client is None or client_address[0] == self.allow_client

    def handle_error(self, request, client_address):
        # Closing a browser tab mid-response must not emit a traceback.
        pass


def explicit_ipv4(text):
    try:
        address = ipaddress.IPv4Address(text)
    except ipaddress.AddressValueError:
        raise argparse.ArgumentTypeError("an explicit IPv4 address is required") from None
    if address.is_unspecified or address.is_multicast or int(address) == 0xffffffff:
        raise argparse.ArgumentTypeError("wildcard, multicast and broadcast addresses are not allowed")
    return str(address)


def detect_lan_ipv4():
    def ip_lines(*args):
        return subprocess.run(["ip", "-4", "-o", *args], check=True, capture_output=True,
                              encoding="utf-8", errors="replace", timeout=2).stdout.splitlines()

    try:
        lines = ip_lines("addr", "show", "up", "scope", "global")
    except (OSError, subprocess.SubprocessError):
        return None
    private = tuple(map(ipaddress.IPv4Network, ("10.0.0.0/8", "172.16.0.0/12", "192.168.0.0/16")))
    candidates = {}
    for line in lines:
        parts = line.split()
        if len(parts) < 4 or parts[2] != "inet":
            continue
        try:
            address = ipaddress.IPv4Interface(parts[3]).ip
        except ValueError:
            continue
        if any(address in network for network in private):
            candidates[str(address)] = parts[1].split("@", 1)[0]
    if not candidates:
        return None

    virtual = ("docker", "veth", "br-", "virbr", "cni", "podman", "dummy", "tun", "tap", "wg", "tailscale")
    candidates = {addr: dev for addr, dev in candidates.items() if not dev.startswith(virtual)} or candidates
    try:
        routes = ip_lines("route", "show", "default")
    except (OSError, subprocess.SubprocessError):
        routes = ()
    for route in routes:
        parts = route.split()
        if parts[:1] != ["default"] or "linkdown" in parts:
            continue
        if "src" in parts[:-1]:
            source = parts[parts.index("src") + 1]
            if source in candidates:
                return source
        if "dev" in parts[:-1]:
            device = parts[parts.index("dev") + 1]
            match = next((addr for addr, dev in candidates.items() if dev == device), None)
            if match is not None:
                return match
    return min(candidates, key=lambda addr: not candidates[addr].startswith(("en", "eth", "wl", "lan")))


def main(argv=None):
    os.environ["LANGUAGE"] = "C"  # Keep argparse's built-in help and errors in English, too.
    parser = argparse.ArgumentParser(description="DuIvy Workbench for WeChat articles")
    parser.add_argument("--bind", type=explicit_ipv4, help="IPv4 address to bind to (default: detect LAN address)")
    parser.add_argument("--allow-client", type=explicit_ipv4, help="only accept connections from this IPv4 address")
    parser.add_argument("--port", default=8347, type=int, help="listening port (default: 8347)")
    parser.add_argument("--converter", type=Path,
                        default=Path("~/.agents/skills/duivy-article-writer/scripts/markdown_to_html.py"),
                        help="trusted local DuIvy converter script for previews and exports")
    args = parser.parse_args(argv)
    if not 1 <= args.port <= 65535:
        parser.error("--port must be between 1 and 65535")
    bind = args.bind or detect_lan_ipv4()
    if bind is None:
        print("Could not detect a LAN IPv4 address. Check the network connection and the 'ip' command, "
              "or run app.py with --bind to specify a local IPv4 address.", file=sys.stderr)
        return 1
    sys.dont_write_bytecode = True  # Do not create caches in the skill or its Python environment.
    try:
        with Server((bind, args.port), args.allow_client, Workbench(args.converter.expanduser())) as server:
            print("DuIvy Workbench - open this private link:")
            print(f"{server.origin}/login#token={server.access_token}")
            if args.allow_client:
                print(f"Allowed client: {args.allow_client}")
            print("Use HTTP only on a trusted network. Press Ctrl+C to stop.", flush=True)
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                print("Stopping DuIvy Workbench.", flush=True)
    except (OSError, RuntimeError):
        print("Could not start DuIvy Workbench. Check the bind address, port and local configuration.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
